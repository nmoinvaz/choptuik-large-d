# A_all_box_numbers: where Lean's numbers for the four boxes come from (#1329, #361)

## The numbers

[`nk_box_numbers.py`](../solver/inner_conv/nk_box_numbers.py) writes `solver/inner_conv/data/nk_box_numbers{1..4}.json`
and `nk_box_extra.json`, which `lean/tools/gen_nk_box_numbers.py` reads (its docstring is the schema). No box is run
again: each node is `nk_box.py`'s own `Box.sample` without the columns of 1 − X′F′.

- `own`, `R`, `tV`, `tF`, `high`, `wide`, `n`: copied from the run's `s<N>_<i>.npz`; all are upper bounds.
- `q`, `k`, `TE`, `tE`: not stored there; the floats the run's code forms again.
- `Z`, `R`: the ellipses and their bound B from the stored samples; their join gives `nk_box<n>.json`'s Z and R.
- `ydist`: the Y part of the distance of the certified centers of neighboring boxes at their shared end, rounded up.
- `rec_vs_box1`: the distance of the D = ∞ record's center from box 1's at e = 0, with 2⁻⁵² |Y| for its float64 rounding.

Controls: at every node of boxes 1 to 3 the ten norms, w0 and e equal the stored ones bit for bit; in boxes 1 and 3,
which store X′, so do XA, R, tV, tF and B, and box 2's tF and tV follow from one |X′|. Commands and mutations are in
the script's docstring. Box 4 has no json file: formed again on arm64 macOS its norms differ from the stored ones (x86
Windows) in the last units at 10 of 55 nodes, and [`nk_box_norms.py`](../solver/inner_conv/nk_box_norms.py) repeats
that comparison elsewhere.

`gen_nk_box_numbers.py` does not yet write a Lean file from these numbers: its node-shift term 2⁻³¹ B/(a − 1), with B
the ellipse bound, exceeds the stored `R`, and its `q` and ε₁ are too small for its field check.
