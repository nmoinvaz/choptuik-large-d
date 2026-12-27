# A_all_box_numbers: where Lean's numbers for the five boxes come from (#1329, #361)

## The numbers

[`nk_box_numbers.py`](../solver/inner_conv/nk_box_numbers.py) writes `data/nk_box_numbers{1..5}.json` and
`nk_box_extra.json` without running a box again (each node is `Box.sample` less 1 − X′F′'s columns; see its docstring).

- `own`, `R`, `tV`, `tF`, `high`, `wide`, `n`: copied from the run's `s<N>_<i>.npz`; all are upper bounds.
- `q`, `k`, `TE`, `tE`: not stored there; the floats the run's code forms again.
- `Z`, `R`: the ellipses and their bound B from the stored samples; their join gives `nk_box<n>.json`'s Z and R.
- `ydist`: the Y part of the distance of the certified centers of neighboring boxes at their shared end, rounded up
  (pairs 12, 23, 34 and 45; `extra --pair=45` makes the last from the poly.json of boxes 4 and 5 alone).
- `rec_vs_box1`: the distance of the D = ∞ record's center from box 1's at e = 0, plus 2⁻⁵² |Y| for float64 rounding.

Controls: at every node of boxes 1 to 3 the ten norms, w0 and e equal the stored ones bit for bit, as do XA, R, tV, tF
and B with a stored X′ (boxes 1, 3, 4). Box 4's samples (the copied numbers) are Windows AMD64's; q, k, TE, tE and the
controls are arm64 macOS's, where the norms at 10 of 55 nodes differ by at most 1.3e-15 (relative). On x86 those ten
give the stored ones bit for bit ([`nk_box_norms.py`](../solver/inner_conv/nk_box_norms.py), raw `I361-box4norms-win2`).

Box 5's samples are Windows AMD64's, with no stored X′ (as box 2's). Z 0.9626 and R 1.13e-14 come out again from them.
On x86 Linux the ten norms, w0 and e equal the stored ones bit for bit at 28 of the 61 nodes and differ by at most
5.2e-15 (relative) at the other 33. The bit for bit control on Windows (`nk_box_norms.py --box=5`) has not been run.

`lean/tools/gen_nk_box_numbers.py` writes `lean/DSS/NKBoxNumbers.lean` with q from qbRat and ε₁, τ at that q. The
program's R carries τ at the program's radius, the Lean theorem needs it at res/(1 - q), hence +0.57% and +0.25%:
`gen_nk_numbers.py` raises box 2's and box 4's R in `NKStored` to 2.41e-12 and 1.48e-14 (printed 2.38e-12, 1.46e-14).
Box 5 needs no raise: at Lean's τ its R is 1.1276e-14, below the printed 1.13e-14 and below `box5.R` 1.14e-14. With the
stored Z, C, r, the margins −(R + (Z − 1) r + C r²/2) of boxes 1–5 are 9.14e-14, 2.03e-12, 1.36e-13, 1.29e-14, 9.42e-15.
The stored distance of the centers of boxes 4 and 5 is 3.9813e-25, below Lean's budget 3.99e-25.
