# Review of A_all_modes: the count of growing modes at D = ∞ (#361)

Reviewed: [A_all_modes.md](A_all_modes.md) sections 1 to 4, `solver/inner_conv/mode_cert.py` at 37f3c5e75 and its
changes in e4ce67c25 and edaf48808, and the change of `solver/inner_conv/nk_point.py` in 93c1f3b11.

## Verdict

**No fault found that changes the count.**

- The argument of the note is right (section 1).
- The program bounds what it must (sections 2 and 3).
- A probe with its own operator finds every bound it tests above the actual value on the pieces probed, and counts 3
  and 2 where the program does (section 4).
- F1 to F8 are taken (section 5), and so are 1.1 and 1.2. F9 and F10 are closed in cb468e0f4.
- My 1.3 was wrong. The note now bounds the change of K between the float height and ω, and that closes it.

**The certificate** (cb468e0f4, J 60, M 31, 42 pieces): **no fault found, and it shows the count 3.** My own checks of
its records pass, and fail on each faulty copy (end of section 4).

## Findings

None of these changes the count. F1 to F8 refer to the code at 37f3c5e75 and e4ce67c25.

**F1. The bound of X′A divides by 1 − ϱ, which does not bound s̄⁻¹ entry by entry.** `XX` in `piece` takes
\|s̄⁻¹\| y ≤ \|W\| y / (1 − ϱ). The series gives s̄⁻¹ = W (1 + E)⁻¹ − W = a full matrix of size ϱ, so the true bound
adds max(\|Z\|\|W\|) ϱ/(1 − ϱ) times the column sum of y. ϱ was 4e-28 or less on the pieces probed, so the number
does not move. The `sing` bound is right: there the term is a norm.

```diff
-ZW = Zn @ aW + float(Zn.max()) * eps / (1 - eps) * aW.sum(0); XX = (col[:n] / (1 - nu) + ZW @ (Yp + float(ry.max()) * col / (1 - nu))[:, :n] / (1 - trunc)) * ...
+Y2 = (Yp + float(ry.max()) * col / (1 - nu))[:, :n]; ZW = Zn @ aW
+XX = (col[:n] / (1 - nu) + ZW @ Y2 + float(ZW.max()) * trunc / (1 - trunc) * Y2.sum(0) + float(Zn.max()) * eps / (1 - eps) / (1 - trunc) * (aW.sum(0) @ Y2)) * ...
```

**F2. `join` does not check that the pieces are the contour.** It checks that each piece starts where the last ended,
shares one coordinate with its end, and that the three corners are met. It accepts a chain that leaves an edge and comes
back, pieces made with different M2, and records that all carry a `mutate` (3.5). The radius, ρ, Jc and Mc are not in
the records at all. The records that `run` writes on one edge are on the contour, so a normal run is not affected.

```diff
-... assert len(start) == len(rec) and len({(v["center"], v["J"], v["M"], str(v["mutate"])) for v in rec}) == 1
+... assert len(start) == len(rec) and len({(v["center"], v["J"], v["M"], v["M2"], v["mutate"]) for v in rec}) == 1 and rec[0]["mutate"] is None
@@ in the loop, after v and g are read
+        f = 1 if len(goalpost) == 2 else 0; m = 1 - f      # the fixed and the moving coordinate of this edge
+        assert all(abs(x[f] - g[f]) < 1e-9 for x in (at, v["end"])) and abs(g[m] - v["end"][m]) < abs(g[m] - at[m]) and (g[m] - v["end"][m]) * (g[m] - at[m]) >= 0, ("off the contour at", at)
@@ in run
-        ... rec = dict(center=name.split("/")[-1], J=J, ...
+        ... rec = dict(center=name.split("/")[-1], radius=kw["radius"], Jc=kw["Jc"], Mc=kw["Mc"], J=J, ...
```

**F3. `--Jc` or `--Mc` below the centre's extent truncates Y, and the radius does not cover that.** `Point.load` drops
the coefficients. With Jc 60, Mc 35 on `inf130.json` the centre's residual is 3.9e-7, not 1e-13. The defaults 130 and
71 keep the whole file, so the real run is right. Proposed, in `Fields.__init__`:

```diff
+        assert all(v[0] <= int(kw["Jc"]) and abs(v[1]) <= int(kw["Mc"]) for v in json.load(open(name))["Y"]), "the centre is cut off: the radius does not cover it"
```

**F4. The module's docstring describes the method before the border.** X0 is now F₀(t)⁻¹ through the bordered matrix
and N is 1 − X̂B̂(t), not 1 − X0 (1 − PKP).

```diff
-On a piece |t| <= r about l: X0 = inverse of the block 1 - P K(l) P in float64, X' = X0 on the block and 1 elsewhere, K(l + t) = sum K_m t^m. Every column ...
+On a piece |t| <= r about l: X0 = the exact inverse of the block 1 - P K(l + t) P, through a bordered matrix B(t), X' = X0 on the block and 1 elsewhere. Every column ...
-the phase of det(1 - P K P) over the piece comes from log det(1 - N) = -sum tr(N^k)/k, N = 1 - X0 (1 - P K P), with an error bound in the nuclear norm of l^1.
+the phase of det(1 - P K P) = det B det s over the piece comes from log det(1 - N) = -sum tr(N^k)/k, N = 1 - X^ B(t), and from the integral of tr(s^-1 s'), with the error bounds of proof/A_all_modes.md section 4.
```

**F5. `run` aborted with `AssertionError` when the step grew too far. Fixed on the branch.** The step grew toward
ν/slope with no cap, past σ > −0.3 on the left edge and q < 0.4 far out. f6b4dd016 caps h at 0.29 + min Re and
0.28 (1 + Re), which keeps both asserts true. It changes no bound.

**F6. The radius 2.2e-15 of the center has no record.** `data/nk_certificates.csv` has no row for `inf130.json`,
[A_all_modes.md](A_all_modes.md) gives no command for it, and the file is not in the raw-data repository (searched by
name under `I361*` and by content). It does reproduce:
`nk_point.py inf130.json inf 60 31 --Jc=130 --Mc=71` closes with r = 2.1e-15, exit 0, 124 s on 4 threads. With
J 50, M 27 the same command closes only with r = 3.0e-15 (R 5.14e-16, Z 0.6599). Proposed: name the command in
section 3 of the note, store the file and the log in the raw-data repository, and add the row with
`nk_certificates.py`.

**F7. Nothing in the program ties `Thin` to the matrices K_m, and a wrong order of the recursion is not seen.** `Thin`
is a second implementation of K(l + x). The residuals of Z and Y are formed with it, so an error in it from order 1 on
gives a wrong Z whose residual, formed with the same error, is small. On a scratch copy with one planted sign in the
x-recursion of `Thin.columns`, `dump` accepts the piece (exit 0). Its near is 41404 at the origin piece against 65780
with the right code, so no bound flags it, and its `dlog` is off by 0.525 rad. A planted sign in `Thin.rows` is also
accepted, and the actual residual of Y is then 2.9e11 times its bound. The probe catches both. The code as committed
is right (section 3). Proposed, comparing orders 0 and 1 in every piece:

```diff
             Z.append(z); p, nxt = map(every, zip(*[f_(z[:n, i]) for i, f_ in enumerate(cols)])); ...
+            if m < 2: assert np.abs(th.floats(p) - sum(K[i][:, inc] @ Z[m - i][:n] for i in range(m + 1))).max() < 1e-9 * max(1.0, float(np.abs(Z[0][:n]).sum(0).max())), ("Thin and K disagree at order", m)
@@ the rows
             Y.append(y); p, nxt = map(every, zip(*[f_(y[i, :n]) for i, f_ in enumerate(lines)])); p, nxt = (tuple(v_.T for v_ in q_) for q_ in (p, nxt)); ...
+            if m < 2: assert np.abs(th.floats(p) - sum(Y[m - i][:, :n] @ K[i] for i in range(m + 1))).max() < 1e-9 * max(1.0, float(np.abs(Y[0][:, :n]).sum(1).max())), ("Thin and K disagree at row order", m)
```

With both lines, six pieces at J 30, M 15 pass (exit 0), and each planted sign stops the piece at order 1 (exit 1).
The tolerance has not been tried at J 92, M 41.

**F8. `join` accepts a phase that is not within its error of an integer.** It reports a count when
\|k − n\| + d \lt 0.5, where k is the phase over π and d its bound. Both ends of the upper contour are on the real axis,
where the determinant is real, so a right k is within d of an integer. With the `dlog` of one piece of 214 moved by
0.525, `join` prints 3.167113 ± 7.4e-03 and counts 3 (exit 0). This is the only test over the whole contour, so it
should be sharp:

```diff
-    k, d = phase / np.pi, err / np.pi; near = round(k); sure = abs(k - near) + d < 0.5 and worst < 1 and n == len(rec); ...
+    k, d = phase / np.pi, err / np.pi; near = round(k); sure = abs(k - near) <= d + 1e-9 and worst < 1 and n == len(rec); ...
```

The changed line accepts the right pieces (3.000000, exit 0) and refuses the moved ones (NOT CERTAIN, exit 1).

**F9. The F1 line, as proposed here and committed, still misses a second-order term.** The error of s multiplies
‖s̄⁻¹y‖₁ with y the column of Y P K e. That is at most 1ᵀ\|W\|\|y\| plus ‖W‖ ϱ/(1 − ϱ) ‖y‖₁, since (1 + E)⁻¹ mixes
the components of y. Dividing the first part by 1 − ϱ does not give the second. The term is of size ε ϱ, with ϱ 4.2e-28
or less on the pieces probed (the program itself only asks ϱ \lt 1e-3).

```diff
-... + float(Zn.max()) * eps / (1 - eps) / (1 - trunc) * (aW.sum(0) @ Y2)) * ...
+... + float(Zn.max()) * eps / (1 - eps) * (aW.sum(0) @ Y2 + float(aW.sum(0).max()) * trunc / (1 - trunc) * Y2.sum(0))) * ...
```

**F10. A record names neither the flint versions nor the center's content.** AGENTS.md asks for the versions with every
certificate run. The center is recorded by file name and radius only. Proposed, comparing the hash in `join` and only
recording the versions:

```diff
+import flint
-rec = dict(code=CODE, center=name.split("/")[-1], ...
+rec = dict(code=CODE, flint=flint.__version__ + " " + flint.__FLINT_VERSION__, sha=hashlib.sha256(open(name, "rb").read()).hexdigest()[:12], center=name.split("/")[-1], ...
-len({(v["code"], v["center"], ...
+len({(v["code"], v["sha"], v["center"], ...
```

## 1. The paper argument

The operator was derived from the equations of [A_all.md](A_all.md) section 1 before `mode_cert.py` was opened.

| item | verdict |
|---|---|
| K(λ) of section 1 | right |
| the strip \|Im λ\| ≤ ω with odd harmonics holds every mode once, even ones included | right |
| modes 0 and 1 are exact (h = ∂θY, and h = cZ) | right |
| Lemma 1 (homotopy, no commuting, compactness, analyticity, multiplicities) | right; see 1.1 |
| the version with the center's operator (end of section 4) | right; see 1.2 |
| mirror argument, real axis included | right |
| top edge at a float height instead of ω | right with the bound of 1.3; my first reason was wrong |
| bound to the right, every p ≥ 1 and complex λ | right |
| bordered inverse, both Schur formulas | right |
| r_Z, r_Y, the error of s as \|Y(t)\| r_Z | right |
| inverse of s by its series, error terms, a zero of det F₀ cannot pass | right |
| high harmonics and powers at complex λ, 1/(2x) + (1 + max(0, −σ))/x², the shift by one harmonic, ĥ | right |
| paths back into the block, weighted by χ(m) − χ(m+2) | right |
| phase: branch, traces k ≤ 6, the rest, ∫tr(s̄⁻¹s̄′), trace bound of the error of s | right |

1.1. Lemma 1 asks that every column has norm below 1. With infinitely many columns it needs a uniform bound below 1.
The program's class bounds give one. Proposed: "every column of 1 − X′(1 − K(λ)) has norm at most some θ < 1".

1.2. The matrix whose determinant is followed is not PK̄P. It is the block of the center's operator on the finite box,
without the paths that leave the box and come back. The homotopy still holds, because those paths are bounded by the
triangle inequality with the rest of the column. Proposed: say "the box block of the center's operator".

1.3. The top edge is run at the float nearest ω, not at ω. I wrote here that every piece certifies a disc far larger
than the rounding, so that no singular point lies between the two heights. That is wrong: neighboring discs only
touch on the edge, so near those points they do not reach above it.

The note now bounds the change instead (section 2). With K = AN, X′(K(λ′) − K(λ)) = X′A((λ − λ′)A′N′ + N′ − N). For
Re λ ≥ −0.1, |A| ≤ 1/0.9 and |B′ − B| ≤ |B|d/1.9, where |λ′ − λ| ≤ d. So a column of X′K changes by at most
‖X′A‖d(‖N‖/0.9 + ‖c‖ ‖B‖q/1.9), q = ‖W‖ρ‖Y‖/2 + ‖c‖. This is right, and so is `edge` in `mode_cert_table.py`. From
my own norms of the fields the constant is 354.7 (the note: 355).

## 2. The code

`mode_cert.py` at 37f3c5e75. u is the unit roundoff, g4(k) = 4.04 (k + 4) u. "Fine" means that the quantity bounds what
it must and that its rounding is covered as stated.

| quantity | what it must bound | float64 rounding and its cover | verdict |
|---|---|---|---|
| `Fields`: f, e, n | fields of the center, float error, norms | error from `floats()`; norms times 1 + 1e-12 | fine |
| R, dw, dY | distance of the center from the zero | R + 1e-25; dw adds \|w − float(w)\| | fine |
| dc, dW, dZ, dG | change of c, cY, Z, cZ within R | times 1 + 1e-9, plus 1e-300 | fine |
| `kap` | relative change of A and B with ω | larger of 3/(2ω) and 1/0.7 | fine |
| `defect` | change of K without the outer A | times 1.01 | fine |
| `Tail` | sum of profile convolutions beyond a shift | times 1 + 1e-9, plus 1e-30; negative shift gives inf | fine |
| `far`, `farj`, `first`, `onec`, `tY`, `home` | the path classes of A_all.md 3 | inside `Tail` | fine |
| `toep` | product with a field, rows minus columns in harmonic | exact copies of the floats | fine, no transposition |
| k, R0, low, C and the moduli | I(Yh), G I(Yh), W I(Yh) + ch, c | `round` = g4 of the three inner sizes + 4e-14, on the moduli | fine |
| M2, Lm, N1, jc, mc | box, columns j ≤ J + 1 and \|μ\| ≤ M2 | none | fine |
| `times_c` | C diag(v) low in chunks of 8 powers | inside `eta` | fine |
| `left` | sums of moduli over the paths of order m | enters through `dlt`, `zo` with 1.01 to spare | fine |
| sg, ĥ, a, b, qa, qb, q | factors on the whole disc | `eta` | fine; F5 for the step |
| h(d) | Σ over m > d of (m + 1) q^m | none needed | fine |
| K, F0, X, V, W̃, B̂, X̂ | any choice is valid | not used as bounds | fine |
| col, N0, nb, H, Np, Nm | ‖N(t)‖ on the disc | g (col·\|B̂\| + 1), and `dlt` = rest(D + 1) + eta·rest(0)·1.01 | fine |
| `nu` | column sums of N | times 1 + 1e-9, refused from 0.9 | fine |
| `rz`, `ry`, `eq`, `qc` | residuals of Z and Y, Y(t) P K e | replaced at e4ce67c25 | see section 3 |
| `ec` | error of s by column, \|Y(t)\| r_Z | times 1 + 1e-9, plus 2e-15 k Σ\|Z_m\| r^m | fine |
| `es`, `eps` | s̄⁻¹ (s − s̄) | times 1 + 1e-9, refused above 0.1 | fine |
| x, `sing` | columns of Z s⁻¹ Y P K e | 4e-16 (len W + k + 4) on the moduli | fine |
| `ends`, `derr` | trace term of s − s̄ at both ends, higher powers | 1e-13 on \|W\| | fine, indices checked (3.3) |
| So, Ro, Kc, `zo` | rows outside the block of a column | `eta` times Ro(0) | fine |
| `XX`, `XA` | columns of X′A in the block | times 1 + 1e-9 | see F1 |
| `env`, `lev`, `land` | paths into the block, by landing harmonic | from `XX` | fine |
| `cut`, `back`, `err` | paths out of the box, and back; the center's error | tails as above | fine |
| `total` | each column of j ≤ J + 1, \|μ\| ≤ M2 | zo times 1 + 1e-9, reg + sing times 1 + 1e-9 | fine |
| `high` | every column with j ≥ J + 2 | scalar, rounding far below its slack | fine |
| `beyond`, `wide` | every column with \|μ\| ≥ M2 + 2, any split z | the same | fine |
| Traces, v3, t3, `nuc` | log det(1 − N), k ≤ 6 and the rest | `nuc` = Σ dlt + g Σ(col·\|B̂\| + 1); 1e-6 per end | fine |
| `inverse_series`: W, rest | s̄ W = 1 + rest on \|x\| ≤ 1 | 400-bit balls; rest refused from 1e-3 | fine |
| `inverse_series`: log, error | integral of tr(s̄⁻¹ s̄′) | ball radius twice, plus 1e-12 | fine |
| `right` (method and command) | ‖K‖ for Re λ ≥ R | stops at 0.99, not 1 | fine |
| `join` | that the pieces are the contour | 1e-12 on shared coordinates, 1e-9 on ends | see F2 |

The seams were checked: the columns j = J + 1 are computed one by one and j ≥ J + 2 are in `high`; \|μ\| ≤ M2 (M2 is
odd) are computed one by one and \|μ\| ≥ M2 + 2 are in `wide`. Both signs of μ are columns. No bound of a column is
taken at the middle of the piece and used on the disc: a, b enter through the Taylor orders with r qa, r qb, and
every scalar bound uses σ = Re l − r and ĥ.

## 3. The integer residuals (e4ce67c25)

The commit replaces the rows `rz`, `ry`, `eq`, `qc` of section 2. Z(x), Y(x), their residuals and q = Y(x) P K e are
now formed with K(l + x) applied in integers times 2⁻¹⁶⁰ (class `Thin`). Read line by line:

| part | what was checked | verdict |
|---|---|---|
| `times` | Kronecker packing: a row has room for the widest product, the parity of every call matches, harmonics outside the product give 0 | fine |
| `adjoint` | it is the transpose of `times`: the sum over (j, m′) of z(j, m′) f(j − i, m′ − m) | fine |
| `columns` | the recursions of B(l + x) and A(l + x) order by order; g cut at the power N1 + 1, the middle at N1, every step at \|μ\| ≤ Lm, the cuts of `Count.__init__` | fine |
| `rows` | the same three steps in the reverse order, on every column of the box | fine |
| `half` | B without λ in both directions, as in the float matrices | fine |
| data | the float64 fields, ρ = 41/1024 (a dyadic number), w and the border's float U, V are taken as exact; the distance to the true centre stays with `err` | fine |
| `rz`, `ry` | \|residual\| by order times r^m; the float conversion of the integers is covered by 1 + 1e-12 | fine |
| orders above the last | see below | proved |
| `eq` | ‖Y − Y_poly‖ ‖K e‖, the tail `L0`, and 1e-15 Σ\|q_m\| for the conversion | fine |
| `SLACK` | see below | right, not proved as written |

**The tail.** ‖K_i‖ r^i ≤ (i + 1) q^i times the moduli of K₀, since A and B are geometric series in x with ratios
q_a, q_b. The polynomial Z has degree d, the order i + m is above d for i ≥ d − m + 1, and

```math
\sum_{i>e}(i+1)q^i=\frac{q^{e+1}\left((e+2)-(e+1)q\right)}{(1-q)^2}\le h(e)=\frac{(e+2)\,q^{e+1}}{(1-q)^2},\qquad e=d-m,
```

so `h(len(Z) - 1 - m)` is right. The border's U, V do not depend on x and have no tail. *Proved.*

**`SLACK`.** The code states that 1e-30 covers all cuts but gives no count. A cut errs by 2⁻¹⁶⁰ ≈ 7e-49. It enters an
entry through at most some 1e4 field coefficients times entries of Z or Y of at most 1e11, and in the sum weighted by
r^m the recursions amplify it by at most 1/(1 − q) \lt 2. That is below 1e-32. One such sentence in the docstring
would do.

**The note's new text** (7d117906e, "r_Z and r_Y in integers") states what the code does. "They add up to less than
10⁻³⁰ an entry" is the claim above, stated without the count. The order-by-order recursion, the list of what enters
exactly and the bound of the error of s as |Y(t)| r_Z agree with `Thin` and `piece`.

## 4. The probe

`solver/inner_conv/mode_probe.py` builds c, W, G and K(λ) from the center's Y with numpy alone, on a box with more
than 30 extra powers and harmonics. Its usage is in its docstring. Unless stated, the block is J 30, M 15 with M2 25,
`--Jc=60 --Mc=35`, the center is `inf130.json`, and `mode_cert.py` is that of e4ce67c25. This center has a residual of
3.9e-7 at that cut (F3), so these runs test the bounds, not the theorem.

| check | what it takes from `mode_cert.py` |
|---|---|
| `columns`, `phase`, `count` | only the bounds it tests |
| `series` | the bordered matrix, the polynomial for s, its error |
| `residuals` | the float fields, the border's U and V, the polynomials Z, Y, q. K is applied a second time in 200-bit balls |

**Columns.** The norm of every column of 1 − X′(1 − K(λ)) at random λ in the disc, over the piece's bound. Six pieces,
largest ratio by class:

| piece (center, radius) | block | in the box | j \gt J + 1 | \|μ\| \gt M2 |
|---|---|---|---|---|
| −0.1 + 0.05i, 0.05 | 0.999599 | 0.997522 | 0.735205 | 0.000014 |
| −0.07 + iω, 0.03 | 0.999327 | 0.996369 | 0.756961 | 0.000005 |
| −0.1 + 1.9i, 0.15 | 0.999446 | 0.995570 | 0.697923 | 0.000016 |
| 1.0 + iω, 0.12 | 0.999754 | 0.998877 | 0.784461 | 0.000184 |
| 1.5 + 1.0i, 0.3 | 0.999494 | 0.998716 | 0.778034 | 0.000768 |
| 73 + 2i, 0.5 | 0.999946 | 0.999141 | 0.385721 | 0.057833 |

No ratio is above 1. The same holds at J 40, M 21 on the corner piece (0.999353, 0.999575, 0.771819, 0.000353). The
bounds of the block and box classes are close to the truth.

**Phase and error of s.** `phase` follows log det(1 − PKP) by `slogdet` in 200 steps. `series` compares the polynomial
for s with the inverse of the probe's own bordered block.

| piece | \|phase − `dlog`\| | `derr` | largest error of s by column |
|---|---|---|---|
| −0.1 + 0.05i | 4.5e-10 | 3.7e-6 | 4.2e-18 |
| −0.07 + iω | 7.4e-10 | 8.3e-6 | 1.9e-17 |
| −0.1 + 1.9i | 1.2e-7 | 1.4e-5 | 2.5e-17 |
| 1.0 + iω | 4.0e-8 | 4.3e-6 | 2.1e-17 |
| 1.5 + 1.0i | 3.6e-7 | 5.2e-5 | 4.3e-17 |
| 73 + 2i | 4.9e-15 | 2.0e-6 | 1.3e-17 |

The errors of s are covered: the bounds are 2.3e-16 to 7.3e-16, and no column sum passes 0.18 of its bound. Three
pieces placed on the zeros 0, 1, 2 are refused by `dump` (exit 1).

**Residuals.** The largest actual residual over its bound, at 4 points of each disc:

| piece | of Z | of Y | error of s | q on far columns | tail above order 1 |
|---|---|---|---|---|---|
| −0.1 + 0.05i | 1.0000 | 0.9979 | 0.0156 | 0.0016 | 0.234 |
| −0.07 + iω | 1.0000 | 0.9998 | 0.0122 | 0.0021 | 0.022 |
| −0.1 + 1.9i | 0.9999 | 0.9948 | 0.0372 | 0.0017 | 0.072 |
| 1.0 + iω | 1.0000 | 0.9936 | 0.0093 | 0.0008 | 0.098 |
| 1.5 + 1.0i | 0.9997 | 0.9967 | 0.0743 | 0.0021 | 0.235 |
| 73 + 2i | 1.0000 | 0.9998 | 0.0338 | 0.0299 | 0.818 |
| corner, J 40, M 21 | 1.0000 | 0.9986 | 0.0317 | 0.0025 | 0.022 |

Every ratio is at most 1 (1.0000 is rounded). The tails at orders 2 and 3 are smaller than at order 1.

**A second count.** `count` takes the winding of det(1 − PKP) by its own code, and finds the zeros by
Newton. It shares only the center file with the program.

| contour | winding | determinants | zeros found | exit |
|---|---|---|---|---|
| −0.1 to 73, J 40, M 21 | 3.00000000 | 173 | 0, 1, 2 | 0 |
| −0.1 to 73, J 60, M 31 | 3.00000000 | 175 | 0, 1, 2 | 0 |
| −0.1 to 1.5, J 40, M 21, `--want=2` | 2.00000000 | 185 | 0, 1 | 0 |
| −0.1 to 73, J 30, M 15, `--mutate=sign` | 2.00000000 | 123 | 0.974 ± 0.278i | 1 |

The count is that of a float computation at one truncation. It is evidence, not a bound.


**Controls.** Each must be seen. "Piece" is the one at the origin unless named. All on e4ce67c25.

| control | what fires | exit |
|---|---|---|
| `mode_cert.py --mutate=half`: `dump` accepts the piece | `columns`: block above its bound (1.000017) | 1 |
| the same piece | `phase`: off by 0.14; `residuals` fail | 1, 1 |
| `mode_cert.py --mutate=inverse` | the program refuses the piece (ν 1.258) | 1 |
| `columns --mutate=inverse` | block 6032 times its bound, box 1.60 | 1 |
| `columns --mutate=sign` | box 1.17 times its bound | 1 |
| `phase --mutate=reverse`, `--mutate=sign` | off by 2.23 and 0.92 | 1, 1 |
| `series --mutate=rows`: rows and columns of the error of s exchanged | the trace term needs 1.097 of what is given | 1 |
| `residuals --mutate=sign`, `--mutate=h` | residuals and tails above their bounds; the tails alone | 1, 1 |
| one piece removed before `join` | "no piece starts at" | 1 |
| corner B = 1.5 | the count is 2 (below) | |
| ĥ set to 0 on the corner piece | **nothing** | 0 |

The last control does not fire, and this probe cannot make it fire. With ĥ = 0 the bounds `total`, `high`, `wide`, `rz`,
`ry` and `ec` agree with the right ones to six digits. ĥ is at most r, and it moves a factor 1/(nω) by 5e-4 or less
where it enters. So ĥ rests on the argument on paper (section 1).

**The program on a small contour.** J 30, M 15, 69 pieces in five stretches, with `--goal=1e6`, so the columns are not
below 1 and `join` says NOT CERTAIN (exit 1). The phases are 3.000000 ± 2.1e-03 for the contour to 73 (60 pieces) and
2.000002 ± 1.4e-03 for the contour to 1.5 (30 pieces). Here ± is the program's bound of the phase over π. At
37f3c5e75 the same contours gave 3.000000 ± 7.4e-03 (214 pieces) and 2.000002 ± 8.1e-03 (35 pieces).

**The certificate's records** (`records`, 42 pieces in seven files, code cb468e0f4, J 60, M 31). It does not import
`mode_cert.py`. The 51 hashes both machines list are those of cb468e0f4 and of the `inf130.json` reviewed here.

Run it from the folder of the records, with `REPO` the checkout and `C` the path of `inf130.json` (SHA-256
b8c874d4107d...; I find no copy in the raw-data repository).

    python $REPO/solver/inner_conv/mode_probe.py records $C right.jsonl top1.jsonl top2.jsonl top3.jsonl left1.jsonl left2.jsonl left3.jsonl --rev=cb468e0f4 --op=1

The contour to 1.5 is `midR.jsonl`, `midT.jsonl`, `top3.jsonl` and `left1` to `left3`.

| check | contour to 73 | contour to 1.5, `--bound=1.5 --want=2` |
|---|---|---|
| pieces that chain over the half contour, no gap | 42 of 42 | 27 of 27 |
| largest column: block, high, wide | 0.861514, 0.584805, 0.722720 | 0.533018, 0.584805, 0.722720 |
| phase/π, sum of the records | 2.999999887 ± 2.3e-03 | 2.000003673 ± 2.3e-03 |
| phase/π, my determinant | 3.000000000 | 2.000000000 |
| largest difference of a piece's phase from mine | 8.4e-07 | 6.7e-06 |
| smallest radius on the top edge | 0.0400 (25 pieces) | 0.0400 (5) |
| smallest radius on the left edge | 0.0450 (16) | 0.0450 (16) |
| largest column plus the change between the heights | 0.861514 | 0.711597 |
| exit | 0 | 0 |

Here ± is the program's bound. The two heights differ by at most 2.23e-15, and the change is at most 8.73e-06. So the
radii are 0.03 or more on both edges.

| faulty copy of the 42 records | what fires | exit |
|---|---|---|
| a file with one piece's end moved | no piece starts there | 1 |
| a file with one column at 1.01 | column not below 1 | 1 |
| `--mutate=hole`, `end`, `disc` | the chain breaks; the disc does not reach its end | 1 |
| `--mutate=column` | column not below 1, between the heights too | 1 |
| `--mutate=phase` | phase/π 3.095 | 1 |
| `--mutate=center`, `code` | the hashes differ | 1 |
| `--mutate=top`, a top piece of radius 0.02 | below 0.03 | 1 |
| `--mutate=height`, the top edge off by 1e-6 | a column reaches 3.9e3 | 1 |
| `--mutate=sign --op=1`, a sign of my operator | my phase/π is 2 | 1 |

Limits of this check. The column bounds and `derr` are read from the records, not computed again; the probes above
tested them on pieces of their own. The bound to the right of 73 is the program's `right`. The loop about 1 and its
run with `--mutate=half` were only added up: 1.000000 ± 3.5e-06 and 0.000000 ± 2.2e-06. The note's table of section 5
agrees with the records, and `data/mode_cert.csv` holds exactly their rows.

## 5. The two later changes

**edaf48808** (`mode_cert.py`). F1 to F4, F7 and F8 are in as proposed, F1 with the gap F9; F5 was in f6b4dd016.
F6, 1.1 and 1.2 are taken in 2850ecd45 and 14de51efd; my 1.3 was taken there and is replaced
since. `join` now also compares a hash of the
four program files, the radius, M2, Jc and Mc, and asks that each piece lie on its edge and move toward its end.
`mode_cert_table.py` adds up `dlog` and `derr` by stretch; nothing to report.

**cb468e0f4** closes F9 and F10, by reading: the XX line is the one of F9, each record names the flint versions, the
center's hash and ϱ (`trunc`), and `join` compares the hash.

The old and the new `join` on the crafted files (`mode_probe.py crafted`). The old one ran on e4ce67c25's records, the
new one on the same records with the new fields added.

| file | old `join` | new `join` |
|---|---|---|
| base | 3, exit 0 | 3, exit 0 |
| leaves an edge and comes back | 3, exit 0 | "off the contour", exit 1 |
| pieces with two values of M2 | 3, exit 0 | refused, exit 1 |
| all records marked `mutate` | 3, exit 0 | NOT CERTAIN, exit 1 |
| one piece removed | refused, exit 1 | refused, exit 1 |
| one `dlog` moved by 0.525 | 3, exit 0 (F8, on 214 pieces) | 3.167113, NOT CERTAIN, exit 1 |
| one record with another code hash | | refused, exit 1 |

`run` with `--Jc=60 --Mc=35` now stops: "the center is cut off" (exit 1). So the commands of section 4 with that cut
need e4ce67c25. With Jc 130, Mc 71 and the block J 30, M 15 the final code passes the two assertions of F7,
and the probe passes on two pieces (all four checks, exit 0):

| piece | block | in the box | j \gt J + 1 | \|μ\| \gt M2 | \|phase − `dlog`\| |
|---|---|---|---|---|---|
| −0.1 + 0.05i | 0.999571 | 0.997523 | 0.735205 | 0.000014 | 1.2e-10 |
| 73 + 2i | 0.999946 | 0.999141 | 0.385721 | 0.057754 | 4.0e-15 |

**93c1f3b11** (`nk_point.py`). A weight of the high-harmonics bound is now kept only if the norms built with it contract
(q \lt 1), through `near` where one is given. It chooses a weight and changes no bound. A weight whose norms cannot be
enclosed is still dropped: `near` calls the exact enclosure and returns nothing, so q is infinite. The radius of this
review's center still closes: `nk_point.py inf130.json inf 60 31 --Jc=130 --Mc=71` gives r = 2.14e-15, under the 2.2e-15
of the run (exit 0, 77 s). The new choice was not exercised on `nk_box.py`.
