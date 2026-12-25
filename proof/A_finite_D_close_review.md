# Review of the code that closes the gaps of the single-D review (#89)

Independent review of `git diff 4c490ab6a..3f9f13409` (`c_change_89.py`, `nk_box_second_point.py`, `columns_89.py`,
`shift_guard_89.py`, one line of `nk_box_second.py`, [A_finite_D.md](A_finite_D.md)). I wrote none of it. The bound of
section 1 was derived from [A_all.md](A_all.md) 1, 6, 7 before I read `c_change_89.py`. Status words as in
[AGENTS.md](../AGENTS.md). Code in `solver/inner_conv`: `review_close_89.py`, `review_close_faults_89.py`,
`data/review_close_faults_89.csv`. No reviewed file is edited.

**Since this review** the diffs of findings 2 to 5 are in the files, and `verified` has the control section 5 asks for.
The fault table was run again on that code: F18 and F22 are now seen and F21 fails the verdict itself, so the checks see
7 of the 22 faults, 9 with `--check`. Findings 1 and 6 are left as they are.

## Verdict

No number moves: a bound, a solver and a distance of my own reproduce every verdict. Six findings, none changes one:

| # | item | verdict | where |
|---|---|---|---|
| 1 | the four rows of the change of c | stands; one row is 30 times looser than needed | `c_change_89.py:100` |
| 2 | the verified vector | gap: "the true changes are continuous along the segment" is not derived | A_finite_D.md:53 |
| 3 | the cone condition e m² < ρ | stands; **wrong** text: "again in exact fractions" is not run; "theorem certified" too strong | A_finite_D.md:56, :65 |
| 4 | distance and join | distance stands; join: gap (uniqueness radius inflated), pack count, provenance | `nk_box_second_point.py:110, 120, 190` |
| 7 | `columns_89.py` | stands: tests the operator the certificate builds, sees an error of 1e-8 in e | `columns_89.py` |

**May #89's single-D part be called certified and reviewed?** Yes, for D = 300, 1000, 10⁴, 10⁵, after two text fixes
(findings 3 and 4) and with the shared inputs of the last section. The box records, their tails (Lemma 1) and
`nk_point.py` are taken as given.

## Second numbers (mine beside the author's)

Mine: `review_close_89.py bound` (arb, 256 bits, own derivation), `join` (exact fractions), `planted` (own float64
solver). The author's: `c_change_89.py`, `data/nk_box_second_point.csv`. Same inputs: stored centers and records.

| D | r_max | ‖Δc‖ author | ‖Δc‖ mine | e m² author | e m² mine | c_x mine | centers apart, author | mine |
|---|---|---|---|---|---|---|---|---|
| 300 | 1.495e-11 | 1.886e-11 | 7.404e-12 | 7.785e-3 | 7.7847e-3 | 0.413 | 1.018e-13 | 1.017871e-13 |
| 1000 | 1.540e-10 | 9.556e-11 | 6.531e-11 | 2.353e-3 | 2.3533e-3 | 0.129 | 9.629e-16 | 9.629023e-16 |
| 10⁴ | 3.468e-10 | 1.450e-10 | 1.385e-10 | 2.361e-4 | 2.3607e-4 | 0.0131 | 1.006e-11 | 1.005956e-11 |
| 10⁵ | 3.765e-10 | 1.501e-10 | 1.494e-10 | 2.362e-5 | 2.3615e-5 | 0.0013 | 9.938e-12 | 9.938468e-12 |

Each is an upper bound, not an estimate. My m agrees with the author's to 9 digits. My solver reproduces the stored
norms
|c|, |E|, |Z| at D = 300 to 1.8e-15, 1.1e-13, 7.1e-14 (round-off; tails 1.5e-16, 1.7e-15, 8.4e-14) and ‖μc‖ = 0.905 (author:
0.905, bound 9.62). The largest actual change of c is 0.355 (D = 300) and 0.419 (D = 1000) of my bound at r = 10⁻⁶ over
every column j ≤ 9 and odd μ (`--full`), and 0.139 of the author's bound at r_max.

## 1. The change of c (stands)

B(ω′) − B(ω) has the multiplier 2pμδω/((2p+iμω′)(2p+iμω)), of modulus at most δω/(2√(ωω′)) since |2p+iμω|² ≥ 4p|μ|ω:
no |μ| weight. For E I use a ball: Φ(·; Y′, ω′) maps the ball of radius d about the center's E into itself if
δ₀ + q(d)d < d, q(d) < 1. Row by row against the author's:
| row | author | reason | mine |
|---|---|---|---|
| a | nc·expm1(ρe/2) | c′ = c·exp(I δE), ‖I‖ ≤ ρ/2 | same |
| z | (a(nY+r) + nc r)/ρ + r/(2ρ)(mc nY + nc mY) | ‖B‖ ≤ 1/ρ; (c′−c)Y′ + c δY; (B′−B)(cY) | last term r nc nY/(2ρ(ω−r)) |
| p | (r(2nY+r) + eρ z(2nZ+z))/2 | δ(Y²); ρ from u in uZ² | same |
| e | p(1+e₁ρnE) + e₁ρ e(nP+p+2nE) + e₁ρ e² | δE(P′−E′) + E(δP−δE); ‖H‖ ≤ 1 | same, as q(d) and δ₀ |

Every constant has a reason; the tails of Z, E, c enter the norms (nY, mY are exact). The author's last term of the z
row is 30 times mine at D = 300 (153 against 5.2 in the factor of r/(2ρ)). It is valid, but needs `mc = ‖μc‖` and
`column_c` (translation covariance of E).

**Finding 1** (simplification). Delete `mc`, `mY`, `column_c` (`n["om"]` is the center's ω):
```diff
-    wterm = arb(0) if mut == "now" else r / (2 * rho) * (mc * nY + nc * mY)
+    wterm = arb(0) if mut == "now" else r * nc * nY / (2 * rho * (n["om"] - r))
```
The verdict does not depend on the change of c: the code's `reach` keeps the cone up to r = 0.10 (6.8×10⁹ r_max), so
m = ‖c‖ + 10⁻¹⁰. The table of ‖Δc‖ and the controls `noyc`, `noloop`, `noexp`, `now` guard a number that decides
nothing. Say so in section 2.

## 2. The verified vector (gap)

A strict componentwise inequality at v suffices by a first-touch argument, not a fixed-point theorem: the rows have
nonnegative coefficients in (a, z, p, e, r), so at the first t where a change along x₀ + t(x − x₀) equals its entry of
v, its row at the true changes is ≤ the row at v < v. The inflation (1+δ), (1+η) only finds v; the strict test at the
exact r is the proof. **Finding 2** (gap): the argument needs E_t ∈ 𝒜, finite and continuous in t. The rows do not give
it; the box program's `grow` does, and the note does not say so. A Banach argument gives it from one scalar test
(`my_bound`). In A_finite_D.md:53:
```diff
-*verified*: every row at the vector is strictly below the vector, and the true changes are continuous along the segment
-from the center to the solution.
+*verified*: every row at the vector is strictly below the vector, and the true changes are finite and continuous along
+the segment from the center to the solution, because E exists in 𝒜 for every x in the ball ([A_all.md](A_all.md) 7, `grow`).
```

## 3. The cone condition (stands; two texts wrong)

e m² < ρ with m ≥ sup c gives ([A_all_spacetime.md](A_all_spacetime.md) 3b, 4): a periodic ray x_h, 1 ≤ x_h ≤ m, with e
≤ u_h ≤ e m² < ρ, so the cone lies in Ω_ρ; and x_ρ − c_max > 0, the start of the symmetric hyperbolic system beyond u =
ρ. Not that the ray is the only one: that needs c_x = e x c E < 1 on 1 ≤ x ≤ m, which the note does not claim and the
code does not check. It holds with the same data: e m²(‖E‖+d) is 0.413 (D = 300), 0.129, 0.013, 0.0013 (table).

**Finding 3** (wrong text). A_finite_D.md:56 says e m² < ρ is tested "again in exact fractions by
`nk_box_second_point.py`". `cone_holds` (`:130`) is called only by `--selftest`; the verdict is `cone["ok"]`, in balls
(`:213`). Control `c05` tests a function the verdict does not use: a copy with `cone_holds` returning False still gives
PASS (F21). Fix, tested (exit 0; with `cone_holds` False, exit 1):
```diff
-    good = inside and overlap and (a_in or b_in) and in_box and cone["ok"]
+    good = inside and overlap and (a_in or b_in) and in_box and cone["ok"] and cone_holds(e, upper_fraction(cone["m"]), rho)
```

**Finding 4** (wording). A_finite_D.md:65 calls "the theorem above" *certified*. The hypotheses (H) and e c_max² < ρ are
*certified*; the theorem (A_all_spacetime.md 5) is *conditional* on them and (H₂), and *proved* by hand. Write that.

## 4. Distance and join

`distance()` stands: balls of 256 bits from exact fractions, `upper()` rounds up, both centers ρ^j-scaled (they agree to
10⁻¹³). My distance equals the author's to 4 digits at all four D. The pack slack is added only if `packed=True`.

**Finding 5** (wrong direction, immaterial). `mine_in_theirs` takes `rt` = the log's r × 1.006 (`:190`) as the
uniqueness radius of `nk_point.py`. The log prints three digits: ×1.006 is right for existence (the zero is within r),
wrong for uniqueness (needs ≤ r). At D = 300 this is the only direction that holds (`theirs_in_mine` is "no"). Margin
80: d + r_min = 5.1×10⁻¹³ against r = 4.07×10⁻¹¹.
```diff
+    ru = Fraction(tr) / Fraction(1006, 1000)                     # uniqueness: the printed r rounded down
-    a_in, b_in = theirs_in_mine(d, rt, r0, r1), mine_in_theirs(d, rt, r0)
+    a_in, b_in = theirs_in_mine(d, rt, r0, r1), mine_in_theirs(d, ru, r0)
```

**Finding 6** (gap, immaterial). (a) `positions` (`:110`) counts the box of the keys of both centers: 5550 absent
positions at D = 300, the saved box (Jc+1)(2Mc+1) has 6771; read Jc, Mc from the log. (b) The selftest threshold
`d − known > 9e-41` (`:240`) is passed by PACK_REL alone (10⁻²⁹), so PACK_DROP = 0 and a count ÷ 4 pass (F13, F14). (c)
`nkp_D.log` is not bound to `c_D.json` by a hash. Each is below the pack slack (10⁻²⁹), itself 10⁻¹⁸ of the radii.

## 5. Planted faults (`review_close_faults_89.py`, 22 faults in copies)
0 = the check passes, 1 = it sees the fault; `cells` = cells of the CSV that change (seen by `--check`, not a failed
verdict).

| fault | cc_self | pt_self | real | cells | result |
|---|---|---|---|---|---|
| F01 tails dropped, F12 no pack slack, F13 PACK_DROP = 0, F14 count ÷ 4, F17 r = r_min/1000, F20 mc ÷ 100, F18 strict test at r/100, F22 strict test always true, F02 \|μ\| weight dropped, F05 float for ball, F09 e₁ = e, F10 m = ‖c‖, F19 e² term | 0 | 0 | 0 | 0 | **pass** |
| F03 exponent ρe/4, F04 dP row ÷ 4 | 1 | 0 | 0 | 0 | selftest only |
| F06 D = 1000 center with the D = 300 record, F07 r of D = 1000 | 0 | 0 | 0 | 0 | **pass** (CLI has no hash check; `one()` has) |
| F08 sign of ω, F15 integers' scale × 2 | 0 | 0 | 1 | 11, 43 | real data only |
| F11 r × 100, F16 radius of Δ ÷ 1000 | 0 | 0 | 0 | 3, 16 | `--check` only |
| F21 cone_holds false | 0 | 1 | 0 | 0 | selftest only (finding 3) |

F18 and F22 hit the proof's own line: no control feeds `verified` a vector it must refuse (add one: 0.5 v from `fixed`).
My `selftest` (six made centers) sees `nozeta`, `noexp`, `nopi`, `omegasign`; it misses `noomega`, `noq`, `noe1`,
`noy1`, `nodelta0`, terms below the slack of every made center I tried.

## 6. `columns_89.py` (stands)
It calls `nodes()` of an `nb.Interval` built from the record, the method that makes the columns the certificate
interpolates and inverts, and compares them with differences of `fx_fields` (another code path) at the exact e: the
operator in use, not a copy. With e × (1+10⁻⁶) and e × (1+10⁻⁸) in `node_fields` (copies) the worst relative difference
is 3.2×10⁻⁷ and 3.2×10⁻⁹ against 10⁻⁹: both FAIL. Limits: 6 columns, D = 300, today's code, nothing in `consts` (N2).
`shift_guard_89.py` stands (`assert` goes under `-O`).

## Shared, and not reviewed
Shared: the equations, the norm, the stored arrays, the record's tails (Lemma 1, added as given), python-flint 0.9.0,
the author (Claude). Independent: my derivation, bound, float64 solver (a forward sweep in the powers; the author's is
an FFT), readers of both centers, distance. Not reviewed: `nk_box_second.py` and `nk_point.py` beyond the one line,
Lemma 1, the hand proofs of A_all_spacetime.md 3b to 5.
