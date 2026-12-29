# What `NKHypNodes3.box_certificate_nodes3` trusts (#1329, leancap, row 146)

`box_certificate_nodes3` is `box_certificate_nodes2` ([leancurv_table.md](leancurv_table.md)) with `hcurv` from `hcurv_of_nodes6`: `C` is the program's own bound
(`nk_point.py` `curvature`, `grow`'s test, `slope`), and the hypotheses of the two theorems that overlapped are merged (header of `NKHypNodes3.lean`). Program lines are
the current ones of `solver/inner_conv/nk_box.py` (box) and `nk_point.py` (point). "Stored" is whether the number is in the repository:
`solver/inner_conv/data/nk_box{1..5}.json` (box, D range, `C`, `radius`, `w` = the Chebyshev coefficients of `ω`), `nk_box_numbers{1..5}.json` (per node `own, R, tV, tF, high, wide, q, k, TE, tE` and the
ten norms `n`; per box the ellipse's `B`), `nk_box_extra.json` (center distances). Not in the repository, only in the raw-data repository or on the machines that ran the boxes: `poly.json` (the coefficients of `Y`),
`X.npy` (the matrices `M_k`), the samples `s<N>_<i>.npz` (`XA`, `w0`, `e` of each node).

## Findings, first

1. **`C` is the program's maximum over the nodes, the Lean needs it at the box-wide extremes (NOT closed).** `join` (nk_box.py:170) takes `C = max_i curvature(r, XA_i, n_i, w0_i, e_i)`, each node with its own
   `XA`, ten norms, `w0` and `e`. `hcurv_of_nodes6` has one `g`: `hgY … hgE` ask `g ≥ n.fld` (the box's norms, maxima over the nodes), `hemax` asks `e ≤ g.e` for all of the box, `hgw` asks `g.w = wlow`
   (a minimum, and `wlow ≤ floor om = |om₀| − Σ|om_k|`, below the nodes' `w0/k`: box 5, 3.690977 against 3.690998, which raises the threshold by 3e-6, inside the margin of the stored `C`), `XA = n.ell.XA` (a maximum). `S(t) = k(t) G(t)` is a series whose coefficients are polynomials with nonnegative coefficients in these numbers, so the Lean's `harith` threshold (a remainder `Σ_{k≥2} s_k t^k`) is at least every node's, and is above the maximum when the nodes differ. On the 61 stored samples of
   box 5 (the run of `nk_box5.json`, code 127a62bd8, samples `s61_<i>.npz` in the folder `inbox5/box5` of the sprite that ran it; `check_leancap.py --box5=DIR`): the program's `C` is 7.9812e8 and the threshold at the extremes 8.1552e8, **+2.18%** (r = 1e-11 and 1e-8
   alike); on 8 planted nodes that differ by up to 1% it is +0.70%. A `C` taken from the program as it is does not satisfy `harith` (the stored `C` is the printed value plus one unit of its last digit, `gen_nk_numbers.py`: 0.1% to 1%, below the 2.18%). Fix, in the program (`join`), one call at the extremes (on the data it is above every node's: checked in `check_leancap.py`, `nodes`):
   ```diff
   -        for v in f: C = top(C, p.curvature(r, float(v["XA"]), dict(zip(names, map(float, v["n"]))), float(v["w0"]), float(v["e"]))[0])
   +        ext = {k: top(*[float(v["n"][i]) for v in f]) for i, k in enumerate(names)}
   +        wl = min(min(float(v["w0"]) for v in f), float(abs(om[0]) - sum(abs(v) for v in om[1:])))          # the Lean's wlow <= floor om, om as in the last line of join
   +        C = p.curvature(r, top(*[float(v["XA"]) for v in f]), ext, wl, top(*[float(v["e"]) for v in f]))[0]
   ```
   The Lean side would need `g`, `Gn`, `D` per node and the norms of the center at node `i` rather than the box's (`node_at_center` ends with `FldCover`, which hides the node's own `growOut`): not done.
2. **The node rows are computed without the margin `R′`.** `hy` and `hw` ask `y1, w1 ≥ (move of the center over the cell) + R′`, with `R′ > t ≥ r` and `t = r₂` the radius of `curvature` (0.02 at the least on box 5, the lower end of its search).
   `sample` (nk_box.py:125-128) passes the move of the center only (`y1 = normY @ k2`, `w1 = aw @ k2`), so `q`, `eps1`, `own`, `R`, `high`, `wide`, `n` of the stored nodes are for `R′ = 0`. The program does grow the norms by `t` a second
   time inside `curvature` (nk_point.py:382, `y1 = r2`), but the contraction of `Φ` on the ball of the row about `E₁` at `y1 + R′` (what `ballContrC_of_nodes` uses) is not computed anywhere.
   `sample` needs `y1 + R′`, `w1 + R′` and the rest follows from it; the effect is of the order `R′/|ω| = 0.5%` in `k`.
3. **The stored `C` is the old one.** The boxes' `C` in `nk_box{n}.json` (box 5: 9.01e9) is from before commit 4aa2a495b (2026-12-26, "bound the second derivative by the majorant's own series"); the current `curvature`
   gives 8.0e8 on the same samples. `n.C` of this theorem is the new value, not stored; `join` must be run again (it needs only the samples and `poly.json`).
4. **`hnumAW` has another form than the program.** The Lean asks `xa_p k + (Σ nX) k de + (Σ nX min(2, k² gap)) Af ≤ aw |ν|` per column (an addition); the program multiplies the whole landing sum by `XA/XA0` (nk_point.py:369-370 `s.reach[2] * land(M2)`,
   nk_box.py:129 `p.reach = (de, k, XA/XA0)`) with `aw[m] ≤ XA0`. Neither implies the other: the difference is `(aw − xa_p) k − c (1 − aw/XA0)`, `c = (Σ nX) k de + (Σ nX min) Af`. Not decided here.
5. **`hr₂R : t < R′`** has no line: `R′` is a Lean parameter (the reach margin of finding 2). `qmov ≤ 2 eps` (inside `hok`, `hokσ`, `hell`) is not computed either: the program computes `q`, the Lipschitz constant of `Q` on the ball (nk_point.py:80-81), not the secant `qmov`
   (stored far norms of boxes 1 and 2: ratio 0.043 and 0.071; leancurv_table.md).
6. `eps1` and `q` of a row (`NodeRow`) are not the program's: the generator `lean/tools/gen_nk_box_numbers.py` sets `q` = `qbRat` rounded up to four digits and `eps1 = 1.01 res/(1 − q)` rounded up; `res < (1 − q) eps1` is checked there, not by the program.

## The table

| argument | what it says | program | stored | trusted for |
|---|---|---|---|---|
| `hn : n.CheckP ρ` | every inequality between the numbers of the box except `1 + ef ≤ XA` (ranges, `Z` column, ellipse `ε`, `τ`, `hclose`: `R + (Z−1) r + C r²/2 < 0`, `Z + C r < 1`) | nk_box.py:158-171 `join` (`between` 161-166, `Z`, `R` 167, `left`, `ok` 171) | `Z, R, C, radius` of each box in `nk_box{n}.json` (`C` old, finding 3) | arithmetic |
| `hr0`, `hr₂`: `0 ≤ r < t` | `r ≥ 0`, `r < t` | nk_point.py:384 (`x > 2 * r`); nk_box.py:169 `r = 2R/max(1e-3, 1 − Z)` | `radius` | arithmetic |
| `cx`, `homegas` | the center: coefficients of `ω` = the stored list `om`; of `Y` | nk_box.py:84-93 `poly` (`w`, `Y`, `Eh`: Chebyshev mixes of the K solved nodes) | `w`: yes (`nk_box{n}.json`, 45 digits). `Y`: no (poly.json) | the stored polynomial |
| `hreal`, `hgaugek` | every `cx k` is fixed by the reflection (`Y_{j,−μ} = conj Y_{j,μ}`); `Y_{0,1} + Y_{0,−1} = 0` | nk_point.py:270-271 `real` (applied at load: nk_box.py:104; the mixes are linear) | no | the stored polynomial |
| `hynorm`, `hwnorm` | `‖Y_k‖ ≤ yk[k]`, `‖ω_k‖ ≤ wk[k]` | nk_box.py:109 `aY`, `aw` (moduli, `1 + 1e-12`), 110 `normY` | `wk`: derivable from `w`. `yk`: no | float64 sums of moduli |
| `hMrefl`, `hnM`, `Mat` | the matrices `M_k` commute with the reflection on the block; `Σ_i \|M_k(i, c)\| ≤ nX[k]` | nk_point.py:285 (symmetrizes each inverse), nk_box.py:90 (`tensordot(Tf, X)`: not symmetrized again), 109 (`nX`, `1 + 1e-9`) | no (X.npy) | the stored matrices; the symmetry of the Chebyshev coefficients is exact only in exact arithmetic |
| `hy`, `hw` (`+ R′`), `hy1x`, `hy1σ`, `hykx`, `hykσ`, `σ`, `ykx`, `ykσ` | `y1`, `w1` hold the move of the center over the cell (and `R′`); in the weights `ρx′` and `(ρ, σ_l)` | nk_box.py:125 (`k2 = min(2, k² gap)`, `w1 = aw @ k2`), 127 (`normY(σ, q) @ k2`) | no | arithmetic; `R′` is not in the program (finding 2) |
| `nd`, `hok : NodeOK2 …` | at node `i`: `E`, `ω₀`, `E = Φ(E)`; `FieldNorms` `g1`, `gx`; `DEHyp` (`E_mid`, `row_j`, `out`, `eps`), `qmov ≤ 2 eps`, `η_j ≤ η_max`; `growOut ≤ Wb, Zb, Pb, Eb`; `step(0) < (1 − q) eps1`, `step(d) ≤ d` in both weights; `FldCover` | nk_point.py:73-82 `State` (`rigorous`: `q`, `eps`, `out`), 193-213 `Exact` (`n`, `row`, `f(out + 2 eps)`), 169-183 `grow` (`step(d) ≤ d`, line 179), nk_box.py:117-121 `change`, 114 (`ω` at the node) | `n` (ten norms, per node): yes; `row`, `out`, `eps`: no; `q`: yes (`q` of `far`, not the row's, finding 6) | values at one point; tests (`step(d) ≤ d`); arithmetic |
| `nodeσ`, `hokσ : NodeSigOK2 …`, `hσ0 : 0 ≤ σ l`, `mv`, `hmv`, `L`, `σ` | the same in the weight `(ρ, σ_l)`, `f = 2` for `σ > 0`; the moved weights `mv m = q-bound e^{−σ m}` for the program's `σ`s | nk_point.py:198-213 (`Exact(σ, 1)`), 354-355 (`sgf`, `sigf`, `moved`) | no | values at one point; arithmetic |
| `E₁`, `hell : EllData2` | the ellipse of the middle node: field, `DEnum`, `qmov ≤ 2 eps`, `gH`, `qbT ≤ qt`, `step(0) < (1 − qt) eps1`, `step(d) ≤ d`, `growOut` of `y1 + R′` | nk_box.py:148-156 `ellipse` (`gH`, `change`, `q`, `d0`) | `B` per box (the two numbers per ellipse); the field numbers: no | values at the middle node; tests |
| `hqn`, `hq`, `hqx` | `q ≤ qq`; `qB(Wn, z1, r1) < 1` and the same in `ρx′` | nk_point.py:80 (`assert q < 0.9`), nk_box.py:134-137 (`Norms(mt, x=q).q < 0.5`, `if not v.q < 1`), 140 (`assert q < 0.9 and tE < 1e-6`) | `q`, `k`, `TE`, `tE` per node: yes | tests |
| `hnode`, `hnodeW`, `hnodeR` | at each node `‖(1 − X′F′) e_p‖ ≤ near.m ρ^p.1` (`j ≤ J+1`, `0 < μ ≤ M₂`), the column of `ω` ≤ `omc.m`, `‖X′F‖ ≤ resc.m` | nk_point.py:342 `Zc` (near columns), 361-362 `zw`, 339 `R`; nk_box.py:143 `own = top(z.max(), zw)` | `own`, `R` per node: yes (the near columns and `ω` are lumped in `own`) | python-flint ball arithmetic at the node, float64 `X′(e_k)` (rounding in `tV`, `tF`: nk_box.py:141-142) |
| `hnodeXA` (`xa`) | `\|a_p(e_i, ω₀)\| · Σ_i' \|Σ_k T_k(x_i) M_k(i', p)\| ≤ xa i p`, per node and column of the block | nk_point.py:339-340 (`col = \|X\|.sum(0) (1 + 1e-10)`, `wt[inb] = col[:n]`, `(wt * mt.ar).max()`; `mt.ar = \|a\|`, 109) with `X` from nk_box.py:115 `Xsum` | no (per-column numbers; the node's `XA` is in the npz) | values at one point |
| `hnum` | `xa k + (Σ nX) k de + (Σ nX_k min(2, k² gap)) Af ≤ n.ell.XA` | nk_box.py:128 (`XA = top(Af, XA0 k + nX.sum k de + grownX Af)(1 + 1e-9)`, `Af = 1/√(1 + (w0/k)²) + e0 + de`, `k = 1/(1 − w1/w)(1 + 1e-12)`) | `XA`: no (npz); `n.ell.XA` is the maximum over nodes, which `join` does not form | arithmetic |
| `hAf` | `1/√(1 + wlow²) + ef ≤ XA` | nk_box.py:128 (`top(Af, …)`), nk_point.py:340 (`Amax`, `top(Amax, …)`) | no | arithmetic |
| `aw`, `haw0`, `hnumAW` | `xa k + … ≤ aw \|ν\|`, `aw ≥ 0`: the weights of the landing sum | nk_point.py:366 (`aw`, `max(aw, Amax)(1 + 1e-12)`), 367-369 `land`, nk_box.py:129 `reach[2] = XA/XA0` | no | arithmetic; form differs (finding 4) |
| `kk`, `hkk`, `hwide`, `Zwide` | `wideNum ≤ n.Zwide`: the bound of the columns at `\|μ\| > M₂` (min over `kk` of `beyond(kk)` + `errf` + the `XA` correction) | nk_point.py:370-371 `beyond`, `wide` (`range(4, M2 + 2 − M)`), nk_box.py:131 (`+ (XA − XA0) min …`), 167 (`Z = top(nz, high, wide)`) | `wide` per node: yes | test (`Z` closes) |
| `hw1nn` | `0 ≤ w1` | the norms are nonnegative | no | arithmetic |
| `g`, `Gn`, `t`, `D`, `ht : t < g.w`, `hgw : g.w = wlow` | `grow`'s numbers at the radius `t`: `g.w` is the node's `w0/k` | nk_point.py:379-382 (`k = 1/(1 − r2/w0) if r2 < 0.99 w0`, `grow(n, s.rf, e0, y1=r2, k=k)`), nk_box.py:143 (`w0 = o["w0"]/k`) | `w0`: no | arithmetic; `wlow ≤ floor om` (`hwlow`) makes it a minimum (finding 1) |
| `htest` | `growStep g t D ≤ D` | nk_point.py:179 (`step(d) <= d`; also `step(1.01 d + 1e-9) − step(d) < 0.0099 d + 1e-9`, which the Lean does not use) | no | test |
| `hgH`, `hgr` | `g.gH = 1`, `g.r = ρ` | nk_point.py:382 (`gH` default 1.0), `s.rf` = `Point.rf` (nk_box.py:70 `--rho`, 41/1024) | `rho` in `nk_box{n}.json` | arithmetic |
| `hemax` | `c + h s ≤ g.e` for all `\|s\| ≤ 1` | nk_box.py:129 `b = e + de`, 143 `e=b`; nk_box.py:170 passes `v["e"]` | `e`: no (derivable from the box, `N`, the node) | arithmetic |
| `hgY`, `hgc`, `hgZ`, `hGn`, `hgE` | `nY ≤ g.Y`, `cn ≤ g.c`, `Zn ≤ g.Z`, `n.fld.Gn ≤ Gn`, `nE ≤ g.E` | nk_box.py:129, 143 (`f = far.n`: `Y, c, W, Z, G, E, P, Y1, Z1, R1` of the node), 170 (`n` passed to `curvature`) | the ten norms per node: yes (`nk_box_numbers{n}.json`); `n.fld` is their maximum (finding 1) | arithmetic |
| `hSup`, `hs0`, `hs1`, `harith` | `Sup ≥ XA k(t) G(t)`, `s0 ≤ XA Gn`, `s1 ≤ XA slopeG`, `2 (Sup − s0 − t s1)/(t − r)² ≤ C` | nk_point.py:379-384 (`sup`, `s0 = XA G (1 − 1e-12)`, `s1 = XA slope`, `f = 2`, `min over x ∈ geomspace(0.02, 2.5, 50), x > 2 r`), nk_box.py:170 | `C`: old (finding 3); `Sup, s0, s1`: no | arithmetic; test (the minimum over `x`) |
| `hr₂R` | `t < R′` | none (finding 5) | no | Lean parameter |

No hypothesis is left that no line of the program computes except `R′` (finding 5) and `qmov ≤ 2 eps` (computed as `q`). Findings 1 and 2 are the two that stop the theorem from being applied to the stored boxes.
