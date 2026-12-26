# What `NKHypNodes2.box_certificate_nodes2` trusts (#1329, leancurv)

`box_certificate_nodes2` is `box_certificate_nodes` ([leanhyp_table.md](leanhyp_table.md)) without `dE1`, `dEx`, `dEσ`,
`EllData.dE`, `hEball`, `hcurv` and `Check.hXA1`. The last one, `1 + ef ≤ XA`, is false for the stored numbers. The table
names what the new theorem takes instead, and the program's line that computes it. The numbers of the first four rows, `r₂`
and `R′` are not stored for the boxes yet.

| argument | what it says | program | trusted for |
|---|---|---|---|
| `hn : n.CheckP ρ` | every inequality between the numbers of the box except `1 + ef ≤ XA` | nk_box.py `join` | arithmetic |
| `hok : NodeOK2 n cx (nd i) i` | `NodeOK` with `dE1`, `dEx` replaced: a field `E_mid`, its row sums `row_j`, `out`, `eps`, `η_max` in the weights `ρ` and `ρx′` (`DEHyp`), `qmov ≤ 2 eps`, `η_j ≤ η_max`; `dE1 = dEprog` | nk_box.py:86-91 `change`, nk_point.py:183-216 `Exact` | values at one point (the midpoint field and its enclosure); arithmetic |
| `hokσ : NodeSigOK2 …` | the same in the weight `(ρ, σ_l)`; `out` and `eps` are the program's `f·out′`, `f·eps′` with `f = 2` for `σ > 0` (a real field's weighted norm is at most twice its moved norm) | nk_point.py:337-355, `Exact` | values at one point; arithmetic |
| `hell : EllData2 ρ n cx E₁` | the numbers of the ellipse: `EllData` with `dE` replaced by `DEnum` (`N = N₀`), `qmov ≤ 2 eps`, `η_j ≤ η_max` for `low = c − hα` | nk_box.py:117-125 | values at the middle node; arithmetic. It also gives `hEball` (`hEball_of_data2`) |
| `hAf` | `1/√(1 + wlow²) + ef ≤ XA` | nk_point.py `Af`, `XA = top(Af, …)` | arithmetic |
| `r₂`, `hr₂`, `hr₂R`, `hr₂w`, `harith` | `r < r₂ < R′`, `r₂ < wlow`, `1/(1 − r₂/wlow) · XA · Gn/((r₂ − r)/2)² ≤ C` | nk_point.py:360 `curvature` | arithmetic; the node rows must be computed at the reach `y1 + R′` with `R′ ≥ r₂` |
| `hqn`, `ykx`, `hykx`, `hy1x`, `hq`, `hqx`, `xa0`, `hnodeXA`, `hnumXA`, `xaW`, `aw`, `hnodeXAW`, `hnumAW`, `L`, `σ`, `hσ0`, `ykσ`, `hykσ`, `nodeσ`, `hy1σ`, `mv`, `hmv`, `kk`, `hkk`, `haw0`, `hwide`, `hnM`, `hnode`, `hnodeW`, `hnodeR`, `homegas`, `hreal`, `hynorm`, `hwnorm`, `hMrefl`, `hgaugek`, `hy`, `hw`, `hw1nn`, `hr0` | as in the table of rows 94 to 96 | | |

- *`qmov ≤ 2 eps`:* the program computes `q`, the Lipschitz constant of `Q` on the ball, and not the secant `qmov`. On the
  stored far norms of boxes 1 and 2 the ratio `qmov/eps` is at most 0.043 and 0.071.
- *`R′ ≥ r₂`:* the program's `curvature` takes `r₂` from 0.02 to 2.5 on top of the far norms. In Lean the node rows must be
  computed at the reach `y1 + R′`.
