# What `NKHypGrow.box_certificate_nodes` trusts (#1329, leanhyp)

`box_certificate_nodes` is `box_certificate` ([leanbind_table.md](leanbind_table.md)) with the statements `hnodesB`,
`hflds`, `hfldsW`, `hF`, `hXAcol`, `hC`, `hnum` and `hW` replaced by numbers at the nodes. This table lists what is
left. Program lines are in `solver/inner_conv/nk_box.py` (box) and `nk_point.py` (point).

| argument | what it says | program | trusted for |
|---|---|---|---|
| `hok : NodeOK n cx (nd i) i` | at node `i`: the center's fields at `(Y_k, ω₀, e_k)` have norms `g1`, `gx` at the weights `ρ`, `ρx′` (`FieldNorms`), `E` is their fixed point, `dE1`, `dEx` bound `(H_{e′} − H_{e_k}) Q(E)` over the cell, `step(d) ≤ d`, the row's `Wb, Zb, Pb, Eb` are at least `grow` at `d = ε₁` and `step(0) < (1 − q) ε₁`, `grow` at `d` is at most `n.fld` (`FldCover`) | `Norms`, `Exact` nk_point.py:183-216; `change` nk_box.py:86-91; `grow` nk_point.py:167 | ball arithmetic at the node (a value at one point); `dE`: `change` |
| `hqn : NodeQ n i` | the row's `q ≤ n.qq` (`hF`'s `q ≤ qq`) | nk_point.py:348 `far.q` | arithmetic (not stored: the row's `q` is Lean's `qbRat`, 17% above the stored `q`) |
| `ykx`, `hykx`, `hy1x` | weighted norms of the center's coefficients in the weight `ρx′`; their move over each cell is at most `y1x` | nk_box.py:93-98 `normY(σ, q) @ k2` | the stored polynomial |
| `hEball` | the real field at every `e` lies in the ball `closedBall E₁ ε₁` of the ellipse | nk_box.py:117-124 (`grow` on the ellipse, `d`) | real field against the field of `Φ̃` (`delta_E` at all real `e`): not derived |
| `hq`, `hqx` | `qB Wn z1 r1 < 1`, `qB Wx z1x r1x < 1` | nk_point.py:215 | arithmetic (holds on the stored far norms of boxes 1, 2: largest 0.0333) |
| `xa0`, `hnodeXA`, `hnumXA` | the weighted column sums of `X′` at the node, and `xa0·k + (Σ nX)·k·de + (Σ nX_k min(2,k²gap))·Af ≤ XA` | nk_box.py:97 | ball arithmetic at the node (column sums of the float `X′(e_k)`) |
| `hell : EllData ρ n cx E₁` | the numbers of the ellipse: the middle node's fields `g` at `e = c`, the moves `y1, w1` of the center, `s`, `dE`, `d`, `Wb, Zb, Pb, Eb` of the ball and the inequalities with `n.ell`, `n.eps1`, `n.fld.qt` (`hC`, `hnum` follow: `hC_hnum_of_data`); `hgaugek`: `Y_{0,1} + Y_{0,−1} = 0` for each coefficient of the center | nk_box.py:117-125 | the same as `NodeOK` at `e = c`; `dE`: `change` |
| `hokσ : NodeSigOK`, `nodeσ`, `ykσ`, `hmv`, `kk`, `aw`, `xaW`, `hnodeXAW`, `hnumAW`, `hwide` | the numbers of `WideAt`: the node's fields at the weights `(ρ, σ_l)` and their moves, `moved(m)` as `mv m` (the least `op e^{-σ_l m}`), `kk`, the weights `aw m` of the block's rows and the column sums at the nodes, `wideNum ≤ Zwide` | nk_point.py:337-355 | the same as `NodeOK` |
| `hnM`, `hnode`, `hnodeW`, `hnodeR`, `hcurv`, `hMrefl`, `homegas`, `hreal`, `hynorm`, `hwnorm` | as in lean/review/leanbind_table.md | | |

## The bound `dE` (nk_box.py:91)

`dE1`, `dEx` and `EllData.dE` bound `(H′ − H) Q(E)`, where `E = H Q(E)` is the field at the node and `H′` belongs to
another `e` of the cell. The program takes `Σ_j η_j row_j + (1 + gH)(1 + η_max) d` with `d = out + 2 eps`. Here `eps`
bounds `E − E_mid`, `E_mid` is the stored field with powers up to `N`, and `out` is the norm of `Q(E_mid)` above the
power `N`.

- At a power up to `N`, `(H′ − H) Q(E) = (H′/H − 1) E`, which is at most `Σ_j η_j row_j + η_max eps`.
- Above `N` it is at most `(1 + gH)` times the norm of `Q(E)` there, and that is at most `out + q eps`: the constant
  `q < 0.9` of the enclosure (nk_point.py:80) bounds the derivative of `Q` itself and has no factor of `H`.

The sum is at most the program's number. This argument is by hand and is not in Lean.
