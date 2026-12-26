# What `NKBindBox.box_certificate` trusts (#1329, leanbind)

`box_certificate n hn cx Mat E₁ …`: for every real `e ∈ [a, b]` of a box the center `Σ_k cx_k T_k(s)` has exactly one zero of `F e` in the ball of
radius `r`, it is continuous in `e`, and it is a real, smooth solution. `n : BoxNumbers` is a finite list of rationals; `hn : n.Check ρ` is every
inequality between them. The named arguments after `hn` say what the numbers bound. Program lines are in `solver/inner_conv/nk_box.py` (box) and
`nk_point.py` (point). "Stored" is whether `nk_box_numbers{1,2}.json` (branch `wip/i361-box-numbers`) has the number.

## 1. The named statements (arguments of `box_certificate`)

| argument | what it says | program | trusted for |
|---|---|---|---|
| `homegas`, `hreal` | the center's `ω` coefficients are the stored list `om`; every center coefficient is fixed by the reflection (real `Y_{j,−μ} = conj Y_{j,μ}`) | `poly` nk_box.py:58-60 (`w`, `Y`), `real` nk_point.py:254 | the stored polynomial |
| `hynorm`, `hwnorm` | `‖Y_k‖ ≤ yk[k]`, `\|ω_k\| ≤ wk[k]` | `read` nk_box.py:67-79 (`aY`, `aw`, with `1 + 1e-12`) | float64 sums of moduli |
| `hMrefl` | the stored matrices commute with the reflection: `M_k(refl i, refl q) = conj M_k(i, q)` on the block | `inverse` nk_point.py:262-270 (last line: `(X + X[g,g].conj())/2`); the Chebyshev coefficients `C = tensordot(Tf, X)` of `poly` nk_box.py:58 are not symmetrized again (exact on the machine tried: 0.0 asymmetry, n = 400, K = 12; not guaranteed by the text) | the stored `X.npy` |
| `hnodesB`, `hy`, `hw` | at each of the `N` nodes (`NodeBd`, with the numbers of `rows[i] : NodeRow`): the norms `Wb, Zb, Pb, Eb` of `W, Z, P, E` on the ball of radius `ε₁` about some `E₁`, and the residual of `E₁` below `(1−q)ε₁`, for `e′` within `de` of the node and `(Y, ω)` within `y1`, `w1` of the center (the arithmetic `qbRat ≤ q`, `s < 1`, `w1 ≤ s\|ω₀\|`, `K ≥ 1/(1−s)` is `Check.hrows`); `y1[i], w1[i] ≥ R′ + Σ_k ‖c_k‖ min(2, k² gap_i (1+η))` | `grow` nk_point.py:167; `sample` nk_box.py:93-98 (`gap`, `k2`, `de`, `w1`) | ball arithmetic (`State`, `Exact`) |
| `hC`, `hnum` | on the ellipse of parameter `ϱ`: the ball of the field contracts (`CNums`), the field's norms `cb, Wb, Gb, y1b, z1b, r1b`, `‖B‖ ≤ kB/ρ`, `‖H̃‖ ≤ gH`, `‖A‖ ≤ A`, `‖Ȧ‖ ≤ Ad`, `‖Ḃ W‖ ≤ bW`, `‖Y‖ ≤ Yb`, and `Y_{0,1} + Y_{0,−1} = 0` | `ellipse` nk_box.py:117-125, `change` 86-91, `grow` nk_point.py:167 | `grow` on the ellipse; the constraint is `Point.real` nk_point.py:254 |
| `hnM` | `Σ_{i∈block} \|M_k(i, c)\| ≤ nX[k]` for every column `c` of the block (so `XO ≥ max(1, Σ t_k nX_k)`, `Check.hXO`) | `read` nk_box.py:78 (`s.nX`), `ellipse` nk_box.py:125 (`XO = top(1.0, nX @ t)`) | the stored `X.npy` |
| `hXAcol` | at each real `e` of the box, for every column `p` of the block: `\|a_p(e, ω)\| · Σ_i \|Σ_k T_k(x) M_k(i, p)\| ≤ XA` (then `hXA_of_cols`, `hXAd_of_cols` give `‖X̂(x)(A f, 0)‖ ≤ XA‖f‖`, `‖X̂(x)(Ȧ f, 0)‖ ≤ XAd‖f‖` for every `f ∈ S ρ`; the harmonics outside the block need `XA ≥ 1 + e`: `Check.hXA1`, `XAd ≥ XA/wlow`: `Check.hXAdw`) | nk_point.py:324 (`XA = top(Amax, (wt * mt.ar).max())`), nk_box.py:97 (`XA` on the neighbors of a node), 111 (`dG·k/w0`) | the weighted column sums of `X′` at each real `e`: the program has them at the nodes and enlarges them by `min(2, k²\|s − s_k\|)` (nk_box.py:93-97) |
| `hflds`, `hfldsW` | at each real `e = c + h x`: `FieldContrE`, the field `E₀` in the ball of `CNums`, `Bd` of `P`, `E` in the weight `ρx′`, `FieldBd` at the weights `1` and `ρx′` with `cn … r1x`, `‖Y‖, ‖Z‖, ‖E‖`, and for `ω` the `Z` in `vW` | nk_box.py:102-109 (`good`, `Norms(mt, x=q, extra=True, near=near)`), nk_point.py:206-216 (`Norms`), 183-205 (`Exact`) | `Norms`, `grow`: float norms plus errors |
| `hnode`, `hnodeW`, `hnodeR` | the value of `‖(1 − X′F′) e_p‖` (`j ≤ J+1`, `0 < μ ≤ M₂`: the near columns only), of the column of `ω` and of `‖X′F‖` at each node `rnode N j` is at most `near.m ρ^j`, `omc.m`, `resc.m` | `Zc` nk_point.py:326, `zw` 345, `R` 323; `own = top(z.max(), zw)` nk_box.py:112; the nodes `node` nk_box.py:32, rounded to `2⁻³⁰` | python-flint ball arithmetic at the node, with the float `X′(e_k)`; the rounding of the float sum `X′(e_k)` is the term `20K·2.3e-16 Σ‖X_k‖(2 + op)` of `tV`, `tF` (nk_box.py:111): **not in Lean** |
| `hF` | at each `e`: a contracted ball of the field with `q ≤ qq` and `‖c‖, ‖W‖, ‖G‖, ‖Y₁‖, ‖Z₁‖ ≤ cn, Wn, Gn, y1, z1` (the columns at the powers `≥ J+2` follow: `zHigh`) | `high` nk_point.py:348 (`far = Norms(mt, extra=True, near=near)`), nk_box.py:112 | `Norms`, `grow` |
| `hW` | `WideAt` at each `e`: the columns at `\|μ\| > M₂` are at most `Zwide ρ^j` from `moved`, `aw`, `wX`, the three weights | `wide` nk_point.py:351-355 (`beyond`, `land`, `moved`, `aw`, `lift` 349) | the exponential weights `Exact`; `aw`, `wX` from `X′` |
| `hcurv` | `‖X′(dF(x) − dF(x₀))‖ ≤ C ‖x − x₀‖` on the ball | `curvature` nk_point.py:360, nk_box.py:138-139 (`C`) | Cauchy's estimate of `X′F″`, not in Lean |

## 2. The inequalities of `BoxNumbers.Check ρ n`

| field | inequality | program |
|---|---|---|
| `hab`, `ha`, `hb`, `hN2`, `hN1000`, `hd1`, `hd1R`, `hK'`, `hη`, `hRR`, `hr1`, `hvr`, `hM₂`, `hc0`, `hc0R` | the ranges (`0 ≤ a < b < 1`, `2 ≤ N ≤ 1000`, `1 ≤ d`, `r < R′`, `r < 1`, `1 < ϱ`, `M₂` odd) | nk_box.py:32 (`node`), 45, 136 |
| `hclose` | `Nums.check ⟨R, Z, C, r⟩`: `R + (Z−1) r + C r²/2 < 0` and `Z + C r < 1` | nk_box.py:139-140 (`r`, `left`, `ok`) |
| `hfloor`, `hlen`, `hwlow` | `1 ≤ floor om`, `\|Re ω̄\| ≥ floor` on the box, `wlow ≤ floor om`, `om.length = K` | nk_box.py:58-60, 142 |
| `hrows` | `NodeArith` at each node: `ω₀ = Σ_k T_k(rnode i) ω_k ≠ 0`, `s < 1`, `w1 ≤ s\|ω₀\|`, `K ≥ 1/(1−s)`, `0 < ε₁`, `q < 1`, `qbRat ρ bk K Wb Zb Pb Eb ε₁ ≤ q`, `ρε₁ < 1`, `ek + de ≤ bk < 1` | nk_box.py:93-98, nk_point.py:167 |
| `hρ` | `ρ = 41/1024` | nk_box.py:45 (`s.fr`, `--rho`) |
| `hcos`, `hcosR` | `c₀ + dN 2⁻³⁰ ≤ cosLow(θ, k)` (`θ = 3.1416 d/(2N)/2^k`), so `≤ cos(πd/2N)` | nk_box.py:134 (`cos`) |
| `hZn`, `hZw`, `hRr` | `(m + τ + ε)/c₀ + ε + τ ≤ Z_family` (near, ω, X′F against `R`) | nk_box.py:130-136 (`between`, `nz`, `nr`) |
| `hZ` | `max(Znear, Zwide, zHigh(…), Zω) ≤ Z` | nk_box.py:136 (`Z = top(nz, high, wide)`), nk_point.py:348 |
| `hεn`, `hεw`, `hεr` | `2 B ϱ^{-d}/(ϱ − 1) ≤ ε` with `B = 1 + XO(2 + A op)`, `1 + XO(A bW opz + Ad G)`, `XO(Y + A G)` | nk_box.py:125 (return), 134 (`eps`) |
| `hq`, `hqt`, `hx'`, `hqq` | `qEll < 1`, `qt < 1`, `1 < x′`, `qq < 1` | nk_box.py:122, 104, nk_point.py:206 |
| `hXO`, `hXO0`, `hXA0`, `hXAd0`, `hXA1`, `hXAdw`, `hwlow0` | `max(1, Σ t_k nX_k) ≤ XO`; `0 ≤ XO, XA, XAd`; `1 + ef ≤ XA`; `XA/wlow ≤ XAd`; `0 < wlow` | nk_box.py:125; nk_point.py:324, 347 |
| `hτn`, `hτw`, `hτr` | `XA·τ(x, j) ≤ τ̄ ρ^j` for all `x ∈ [−1,1]`, `j ≤ J+1`; the same for `ω` (all `\|ω\| ≥ wlow`) and `XA·dG ≤ τ̄_F` | nk_box.py:102-111 (`TE`, `Td`, `Tw`, `dd`, `tV`, `tF`) |
| `hef` | `b ≤ ef` | nk_point.py:347 (`ef = e0 + reach`) |

## 3. Numbers the program does not store yet (item 5), with the line that computes them

The json has, per node: `own, R, tV, tF, high, wide, q, k, TE, tE` and the ten norms `n` of `far`; per box: `ϱ, d, B` of the two ellipses. Missing:

| number | line |
|---|---|
| `XA`, `XAd` (and `w0/k = wlow`, `e`, `de`) | nk_box.py:97 (`XA`), nk_point.py:324; `res["XA"]`, `res["w0"]` are in the npz, not in the json |
| `XO`, `nX` (the column sums of every `X_k`), `Mat` itself | nk_box.py:78 (`s.nX`), 125 (`XO`); `X.npy` |
| the ellipse numbers `cb, Wb, Gb, y1b, z1b, r1b, kB, gH, A` of the chosen `ϱ` (the json has only `B`), `Ad, bW` (the program uses `k Z/ω`) | nk_box.py:117-124 (`g = change(...)`, `gH`, `k`) |
| the chosen `x′` (a different `q` may give each of `TE`, `Td`, `Tw`: the program takes the minimum of each separately, the Lean chain one `x′` for all three) and `Px, Ex` (the `x′`-norms of `P`, `E`) | nk_box.py:102-109 (`good[-1:-6:-2]`, `v.n["P"]`, `v.n["E"]`) |
| `nY, nZ, nE, cx, Wx, Gx, y1x, z1x, r1x` (the fields in the weight `ρx′`), `Zn, Zx` (`Z` in `vW`) | nk_box.py:104-109 (`u = v.n`) |
| the node neighborhoods: `de_i, y1_i, w1_i`, `s, K, ε₁`, the residual of `E₁` | nk_box.py:93-98, nk_point.py:167 (`grow`'s `d`) |
| `m` per family: the maxima `own` split into near columns and the column of `ω` (`z.max()` and `zw`) | nk_point.py:326, 345 |
| `aw`, `moved(k)`, `wX`, `lift`, the weights `σ` of `WideAt` | nk_point.py:349-355 |
| `yk`, `wk` (the norms of the center's coefficients), `om` | nk_box.py:67-79; `omega1..4` are in `NKCenterData.lean` |
| `C`, `r` of boxes 3, 4 and the distances: in `NKStored.lean` / `nk_box_joins.csv` | nk_box.py:139 |

## 4. Findings

1. **`hXA` quantifies over every `f ∈ S ρ`** (`tau_col`, row 83, takes it so). On the even harmonic `(0, 0)`, `|a| = 1 + e`, while the program's `Amax = 1/√(1+ω²) + e`
   (nk_point.py:324) is for odd `μ`: `XA ≥ 1 + e` is an extra requirement of the Lean statement (`Check.hXA1`; `XA` is not stored: it holds if the block
   columns dominate). The fix is a parity lemma (`δG` has only odd harmonics) in `tau_col`, or `max(XA, 1 + ef)` in the number.
2. **`τ` takes the minimum over `x′` separately** for `TE`, `Td`, `Tw` (nk_box.py:102-109); `tau_col`'s chain uses one `x′` throughout, so its `τ` can be larger than the stored `tV`.
3. **`B` of `X′F`** needs `Y_{0,1} + Y_{0,−1} = 0` on the whole ellipse (else the second component of `F̃` adds `|Y_{0,1} + Y_{0,−1}| ≤ ‖Y‖`):
   true because the stored polynomial is linear in coefficients that satisfy it (`Point.real`), a hypothesis of `hnum`.
4. **Two ellipses.** The program picks `(ϱ, d)` per family (`between` for `Z`, for `R`); `box_certificate` takes one `ϱ` and two degrees `d`, `dR`.
   Boxes 1 and 2 have `ϱ = 14`, `10` for both families.
5. The float64 rounding of `X′(e_k)` (term `20K·2.3e-16 …` of `tV`, `tF`) is in the program's `τ` but not in the Lean chain: `hnode` must hold for the exact polynomial.
6. **The ball about the center enters the program in another place.** `NodeNums` asks the norms for every `(Y, ω)` within `R′ > r` of the center at `e`, so `y1, w1 ≥ R′ + Σ_k ‖c_k‖ min(2, k² gap)`.
   `sample` (nk_box.py:93-98) passes the move of the center only. `join` (nk_box.py:139) then calls `curvature` (nk_point.py:360) with each cell's norms, and `grow` has to contract
   there on a ball of radius `r₂ ≥ 0.02`, which holds the ball of radius `r ≤ 3.4e-11`. So nothing is missing in the program, but its stored `y1`, `w1` are not the numbers of `NodeNums`.
7. **`bW` and `Ad`** (`‖Ḃ W‖ ≤ bW`, `‖Ȧ‖ ≤ Ad`, in `hnum`) are not numbers of the program: it uses `k Z/ω` and `A k/ω` (nk_box.py:124). `|∂_ω a_p| ≤ |a_p|/|ω|` and the same for `b_p`
   hold (checked on random numbers by `check_leanbind.py omega`); the Lean statement of `hnum` keeps them as norms of fields, not derived.

