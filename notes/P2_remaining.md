# P2's remaining items: a review plan, and Lemma J's θ₀ checked independently

Issue #988, queue item P2 of [PROOF_QUEUE.md](PROOF_QUEUE.md). P2 ([proof/P2_review.md](../proof/P2_review.md)) and
P2b ([proof/P2b_review.md](../proof/P2b_review.md)) left six certificate items without an independent check
(P2_review.md §5, P2b_review.md §8). This note plans a check of each (§1) and does the smallest (§2). Written
2026-11-19 by Claude (Anthropic) under Nathan Moinvaziri's direction. The reviewer, a helper session, had not worked
on Theorem B's certificates or read P1's transcripts. It read P2_review.md and P2b_review.md first. Not reviewed.
Status words as in [AGENTS.md](../AGENTS.md).

## 1. The six items

Sizes are line counts of the certificate scripts at main b081fbb2. Costs are estimates.

| # | Item | What it certifies, and where | The link that rests on it | Code | What an independent check needs | Cost |
|---|---|---|---|---|---|---|
| 1 | Lemma J's θ₀ | The a priori step of Lemma J. On (1, 1 + δ/2], with m = 1, the affine map with the endpoint value v_S(1 + δ/2) contracts (θ₀ = 5.8×10⁻⁵), so Ψ_out is a Neumann sum there and N(Ψ_out) < ∞. `b8m_lcj.py` (one block near its end), B_chain.md §14, last paragraph | (H-J), and through it Theorem B(1) (B_chain.md §15). Without it, T₀'s contraction does not reach Ψ_out | about 35 lines, on top of Lemma J's secant coefficients | the Γ⁰ entries re-derived from the statement, evaluated on secant coefficients that share no code with `b8m_lcj.py`. P2b's are such coefficients (P2b_review.md §4) | hours (done here, §2) |
| 2 | Lemma 6b₁'s discs, M = 1 | y⁺ analytic on the annular sector 0.0624 ≤ \|ξ\| ≤ 0.2, by 178 validated Taylor discs and their gluing. `lemma6b1_disc.py`, `lemma6b1_cover.py`, `lemma6b1_estimate.py`, A_certify.md §12 | Theorem A(M = 1): lemma 6b, that the continued y⁺ is the Borel sum. Everything in Theorem B(1) starts from Theorem A's box | 215 + 478 + 140 | (a) the covering's geometry and gluing in exact rationals, which is cheap; (b) a second disc certificate in mpmath intervals (Taylor coefficients and a remainder bound for the ODE on each disc), for every disc or a stated sample. A rerun on Windows (#889) reproduced the rows, but a rerun is not an independent check | (a) hours, (b) 2–4 days |
| 3 | (H8) | B8's continuation turned into B5(1)'s data on the inner arc \|x\| = n^γ, δ = (8.2×10⁻⁵, 79.03, 3.231, 6.463), and 122.31 for δ_Φ at d₀ = 10⁷. `b8m_h8.py`, B8_constants.md §8.1–8.3 | B5(1), so B5(2)'s C_E and B7, for n ≥ e^{73.89} (C_selection.md §13.1) | 339 | a reread of §8.2's three pieces by hand, then the conversion in mpmath intervals from B8's printed h. The input h is item 4's, so the check would share it; that is recorded, not avoided | 1–2 days |
| 4 | B8 beyond `--d0` | Lemma B8(1): the bootstrap P(h) < h on 𝒟_n (K = 4, κ = 0.3, κ₁ = 0.6; §7.4 item 1), closing for ln n₀ ≥ 62 and with the normalization offset for ln n₀ ≥ 73.89. `b8_alg.py`, `b8m_bounds.py`, `b8m_scan.py`, B8_constants.md §§3–7 | B8(1), (H8), B5(1) and the gauge range of Lemma LC (C_selection.md §13.1) | 227 + 402 + 84 | a second bootstrap in other arithmetic. P2b's LC majorant covers B8's estimates on the same bands in the light-cone gauge (P2b_review.md §8), and P2 reproduced the formal series and atoms (P2_review.md §5). What remains is B8's own closure with c(0) = c^K(0) + d. P2b's bound algebra could serve, with the sharing recorded; **done** (§7, #1061): an independent second bootstrap closes it | 3–5 days |
| 5 | B5(1) | The inner fixed point W = O(1/n) on the matching domain (κ = 0.3, Z = 0.0085), with the super-solutions x_Φ = (39861, 38849) that enter C_E. `b5_bounds.py`, `b5_formulas.py`, B5_inner.md §§3–5 | B5(1), and so B5(2) and B7. x_Φ is a factor of C_E, the dominant constant of n₀ (notes/P7_scope.md §4.1) | 692 + 288 | a reread of B5_inner.md §4's proof and a second super-solution certificate (b + Lx < x) in mpmath intervals. Its input is lemma S's enclosure over 𝒦 (A_certify.md §4.5), which would be shared | 4–7 days |
| 6 | The M = 3 items | Lemma S(3) and lemma 6b₀(3), which share the majorant code of `lemma6_sector_M.py` and the helpers of `fixed_point.py`, and the 183 discs of lemma 6b₁(3), in `lemma6b1_disc_M.py`, `lemma6b1_cover_M.py` and `lemma6b1_estimate_M.py` (A_lemmas_M.md §§3, 5). A_M_review.md checked the gluing, not the discs | Theorem A(M = 3). It is not on Theorem B(1)'s path. It anchors the truncation sequence that P6 uses | 189 + 520 (helpers), 141 + 598 + 207 | a second majorant implementation for lemma S (the start-value lemma's second implementation, #427, does not cover it), and the disc work of item 2 at M = 3. **Lemma S(3) and lemma 6b₀(3) done** (§9, #354): a second implementation in mpmath intervals certifies both over x̂ ± 10⁻⁶, and on the same series each of the certificate's Lipschitz entries equals or exceeds its own. **Lemma 6b₁(3)'s 183 discs and covering done** (§10, #354): a second implementation in python-flint balls certifies all 183 discs, the 12 start-ray discs on the stored boxes and the 171 arc discs on boxes that contain the certificate's under non-rigorous arc midpoints, and the covering's geometry passes with g₀ = 257 and u₁ = 260 | 3–5 days (done: S(3) and 6b₀(3), §9; 6b₁(3), §10) |

**Order, by cost against the weight of the link.**
1. Item 1. It is the cheapest, and it is on Theorem B(1)'s path (done in §2).
2. Item 2(a), the covering's geometry. It costs hours and sits under the whole chain. Then item 2(b).
3. Item 3, (H8). It is moderate, and it sets the n ≥ e^{73.89} links.
4. Item 5, B5(1). It is the largest, and it carries the dominant constant.
5. Item 4, B8. It is large, and P2b's light-cone majorant already covers part of it.
6. Item 6. It is large and off Theorem B(1)'s path.

## 2. Item 1: Lemma J's θ₀, checked independently

### 2.1 Protocol, fixed before the run

- **Independence.** `b8m_lcj.py` is not opened before the numbers are committed. The Γ⁰ entries are derived here from
  B_chain.md §14's equations. The secant coefficients come from P2b's code (`review_p2b/p2b_lc.py` and
  `p2b_lcj.py`), which shares no code with the certificate (P2b_review.md §1). They are evaluated on P2b's L cell
  (1, 1.025] with every shape set to 1. One fact about the certificate was seen in a search before this protocol
  was written: a comment of `b8m_lcj.py` names the a priori norm "m = 1 on (1, 1 + delta/2], s_V = s_c = 1".
- **The derivation** (the docstring of `solver/proof/review_p2c/p2c_theta0.py`). Plain sup norms on I = (1, 1 + δ/2],
  with m = 1 and unit shapes.
  - S, backward, with B_chain.md §14's kernel bound: Γ⁰_{S,j} = (1 + h_H)/(1 − h_H) sup_I ℓ_{G,j}.
  - V: Γ⁰_{V,S} = |ω| ln(1 + δ/2).
  - c: Γ⁰_{c,j} = ln(1 + δ/2) sup_I ℓ_{F_c,j}.
  - β: Γ⁰_{β,j} = sup_I ℓ_{ĝ,j}/(n − 1).
  - The pseudo-component of δD/(x − 1) is added to ℓ_G and ℓ_ĝ, as P2b adds it.
- **Pass criteria.** θ₀ < 1 on the certificate's class constants (`--h=cert`) and on P2b's own
  (`--h=p2b_lc_cells.json`). The certificate's θ₀ = 5.8×10⁻⁵ is compared, not required. P2_review.md §3.3's
  θ₀ ≤ 1.8×10⁻⁵, from the saved Γ₀, is compared too. A difference larger than a factor 10 is located after the commit,
  by reading the certificate's block.
- **Controls.** `--planted`: the Perron certification on a rank-one matrix of known root, and the Γ⁰ assembly against
  hand values, must pass. `--planted --mutate=perron` must fail. `--mutate=nodecay`, the backward kernel times n₀
  (the certificate's own mutation in B_chain.md §14), must give θ₀ > 1 and exit 1.

### 2.2 Results

**θ₀ < 1 is confirmed. The certificate's Γ⁰ agrees with this one entry by entry, up to the differences explained
below, and its Perron root is 1.08×10⁻¹⁶ against 1.03×10⁻¹⁶ here. The printed θ₀ = 5.8×10⁻⁵ is a valid upper bound,
about 10¹¹ above the root.** The own numbers were committed (59591319) before `b8m_lcj.py` was opened. Logs are in
`solver/proof/review_p2c/`, run with `/Users/nathan/venv-314/bin/python` (mpmath 1.3.0), in about 3 s each.

| run | Perron root of Γ⁰ | certified θ₀ | exit |
|---|---|---|---|
| `--h=cert` (the certificate's class) | 1.029×10⁻¹⁶ | 1.000×10⁻¹² | 0 |
| `--h=p2b_lc_cells.json` (P2b's own class) | 1.029×10⁻¹⁶ | 1.000×10⁻¹² | 0 |
| `--h=cert --rate=half` (the weighted form's kernel factor) | 1.198×10⁻¹⁶ | 1.000×10⁻¹² | 0 |
| `--planted` | 0.2070 (planted 0.2070) | 0.2104 | 0 |
| `--planted --mutate=perron` | 2.054 | 2.069 | 1 (fails as it must) |
| `--h=cert --mutate=nodecay` (pre-set control) | 0.553 | 0.564 | 0 (**did not fire**) |
| `--h=cert --mutate=gaininv` (added after the run) | 9.08×10¹⁵ | 9.27×10¹⁵ | 1 (fails as it must) |

The certified θ₀ sits at 10⁻¹² because the certification's weight search adds 10⁻¹² to its trial root.

- **On L every loop of Γ⁰ is tiny.** The O(1) entries are Γ⁰_{V,S} = |ω| ln(1.025) = 0.0733 and Γ⁰_{c,β} = 0.0247,
  since ℓ_{F_c,β} = 1. Every entry that closes a loop with them is O(ρ) or O(1/n), and ρ = (1 + |x|)²/n ≈ 4/n on L.
  So θ₀ is about the square root of the largest two-cycle, Γ⁰_{c,β}Γ⁰_{β,c} = 0.0247 × 2.2×10⁻³¹.
- **The pre-set control did not fire, and that is reported, not hidden.** The backward kernel times n₀ multiplies the
  S row's O(ρ) coefficients by n₀ and leaves them O(1). The largest loop, S → V → S, then reaches 0.31, and θ₀ = 0.564.
  The certificate's own mutation fires in the weighted norm of the main contraction, where the S row is not O(ρ).
  Here it is not a test. The control added after the run, with that reason recorded in the script's docstring,
  inverts the β row's gain at n = n₀. It is the factor (n₀ − 1)² that a multiplication in place of a division would
  make, and it fails at θ₀ = 9.3×10¹⁵. The inversion for every n ≥ n₀ is unbounded, and P2b's algebra refuses it
  with an error.

### 2.3 The comparison with the certificate

`b8m_lcj.py`'s block (the comment "the a priori norm (m = 1 on (1, 1 + delta/2], s_V = s_c = 1)" and the lines after
it) and its saved Γ₀ (`b8m_lcj.json`) were read after the commit. The certificate's Perron root was recomputed with
this review's certification (`p2c_cert_gamma0.py`, `p2c_cert_gamma0.log`).

| entry | certificate | here | the difference |
|---|---|---|---|
| Γ⁰_{V,S} | 0.07424 | 0.07333 | the certificate integrates dy/y over (1, 1 + δ/2] as δ/2, here as ln(1 + δ/2) |
| Γ⁰_{S,V}, Γ⁰_{S,c} | 4.21×10⁻³², 6.58×10⁻³¹ | 3.39×10⁻³², 5.30×10⁻³¹ | the ratio, 1.242, is the kernel factor (next row). With it removed, the secant coefficients agree to four digits (4.2110×10⁻³² and 6.5832×10⁻³¹) |
| the β row and column | Γ⁰_{β,V} = 5.34, Γ⁰_{β,c} = 27.2; Γ⁰_{S,β} = 3.7×10⁻⁶³ | 4.3×10⁻³², 2.2×10⁻³¹; 3.6×10⁻³¹ | the certificate's shape is s_β = 1/n, here 1: a diagonal scaling, which leaves the Perron root unchanged |
| Γ⁰_{c,S} | 4.24×10⁻³³ | 5.17×10⁻³⁵ | the certificate's c row carries F_c's pseudo-component (fcpL × cpj), which P2b's F_c node does not have (§2.4) |
| the kernel factor | (1 + h_H)/(1 − h_H) = 1.242, with h_H = 0.108 over the whole segment | the same form, with h_H on L, 9.7×10⁻³², so 1.000 | both use the full decay rate, which m = 1 allows. The certificate's h_H is conservative on L |
| Perron root | 1.08×10⁻¹⁶ | 1.03×10⁻¹⁶ | agreement to 5% |
| printed θ₀ | 5.84×10⁻⁵ | 1.0×10⁻¹² | the certificate's power iteration floors each weight at 10⁻¹², and the tight weight needs a ratio of about 4×10²³ (`p2c_cert_gamma0.log`). Its θ₀ is a valid bound, only loose. P2_review.md §3.3's 1.8×10⁻⁵ is a bound of the same kind |

### 2.4 Discrepancies (reported, not fixed)

1. **F_c's pseudo-component on L.** The certificate's c row adds fcpL × cpj (`b8m_lcj.py`, the Gam0["c"] line): the
   derivative of δF_c with respect to sup_{[1,x]}|v_c′|. P2b's F_c node has no such entry (its pseudo-component
   derivative is 0, `p2b_lc.cell_eval`), so P2b's Lemma J and this check omit a term that the certificate includes.
   Which form is right needs the bounded form of F_c on L, which B_chain.md §13.3 does not write out. The term cannot
   change θ₀'s verdict, since the c row's loops are O(ρ). Whether it changes P2b's main θ (0.164, against the
   certificate's 0.176) was not checked.
2. **The printed θ₀ is loose by a factor of about 10¹¹.** That is harmless, because the lemma needs only θ₀ < 1.
   B_chain.md §14 quotes 5.8×10⁻⁵, and P2_review.md §3.3 quotes ≤ 1.8×10⁻⁵. A proposed wording for B_chain.md §14:
   "(θ₀ ≤ 6×10⁻⁵, a loose bound; the Perron root of Γ⁰ is about 10⁻¹⁶, #988)".
3. **This review's pre-set real-data control did not fire** (§2.2). That is a defect of the control, not of the
   certificate.

### 2.5 Reproduce

From `solver/proof/review_p2c/`, with python and mpmath (P2b's modules are imported from `../review_p2b/`):

```
python3 p2c_theta0.py --planted                       # PASS, exit 0
python3 p2c_theta0.py --planted --mutate=perron       # FAIL, exit 1
python3 p2c_theta0.py --h=cert --log=p2c_theta0_cert.log              # theta0 1.0e-12, exit 0
python3 p2c_theta0.py --h=p2b_lc_cells.json --log=p2c_theta0_own.log  # theta0 1.0e-12, exit 0
python3 p2c_theta0.py --h=cert --mutate=gaininv       # theta0 9.3e15, exit 1
python3 p2c_theta0.py --h=cert --mutate=nodecay       # theta0 0.564, exit 0 (the pre-set control; it did not fire)
python3 p2c_cert_gamma0.py                            # the certificate's Gamma0: Perron root 1.08e-16
```

## 3. Item 2(a): lemma 6b₁'s M = 1 covering, its geometry checked independently

Issue #991. Lemma 6b₁ (A_certify.md §12.3–12.4) glues 178 discs of lemma D into an analytic continuation of y⁺ over
A₁ = {25 ≤ |u| ≤ 260, −3π/4 ≤ arg u ≤ 0}. This section checks the geometry of that covering. The discs' own
certificates are item 2(b).

### 3.1 Protocol, fixed before the run

- **Independence.** `lemma6b1_cover.py` and the certificate's check output `lemma6b1_check_1e-9.json` are not opened
  before the numbers are committed. Only the top-level key names of that output were seen while finding the data. The
  inputs are the stored runs `lemma6b1_runs/row_00.json` to `row_11.json`. They give per row ρ_j (the decimal the run
  used), r_j and n_j, and per disc t_jk and its certificate flag. The definitions of the tiles, the gluing order and
  the agreement points are A_certify.md §12.3's statements: a_j = ρ_j − 0.6r_j, b_j = ρ_j + 0.6r_j,
  α_j = 0.6 · (3π/4)/K_j, φ_jk = −(3π/4)(1 − t_jk) and G₀ = {|u| > 257, −3π/4 − 0.4 < arg u < 0}. Here a_j, b_j and
  α_j are taken as exact rationals and π-multiples, not as the certificate's binary floats. A lemma G proof may
  choose its tiles inside the discs, so passing with these tiles proves the gluing on its own.
- **Arithmetic.** mpmath intervals (`iv`, 200 bits) for every quantity involving π, sin or cos, and exact rationals
  elsewhere. A comparison counts only when it is proven. A strict inequality needs the upper end of one side below the
  lower end of the other.
- **What is checked** (`solver/proof/review_p2c/p2c_cover.py`).
  - G1. The data: 12 rows, 178 discs, every disc flagged certified, t_j0 = 0 and t_jK = 1, and r_j < ρ_j.
  - G2. Each closed tile lies in its open disc. The distance from the centre is largest at a corner of the closed
    polar rectangle, so the four corners are checked.
  - G3. The open tiles cover the closed A₁. The bands cover [25, 260] with strict overlaps, and in every row the
    angular intervals cover [−3π/4, 0] with strict overlaps.
  - G4. A second, tile-free route: A₁ is split into closed polar cells, and each cell is proven to lie in one open
    disc. Cells are bisected until that holds, with a cap of 10⁵ cells.
  - G5. The gluing, tile by tile in §12.3's order. Each meeting set M_m (T_m against G₀ and every earlier tile) is
    built from the pairwise intersections not proven empty. M_m must be connected through proven-nonempty overlaps,
    which is undecided if a needed overlap is not proven. The agreement point q_m must lie in T_m and in the partner
    piece. The partner is G₀ for (0, 0), tile (j, k − 1) for k ≥ 1 with q at mid-angle on the arc, and tile
    (j − 1, 0) for k = 0 with q on the ray at radius (a_{j−1} + b_j)/2. The curve along which the two functions agree
    must lie in both discs: for k ≥ 1 the half-arcs, 2ρ_j sin(Δφ/4) < r_j; for k = 0 the ray segments,
    ρ_{j−1} − |q| < r_{j−1} and |q| − ρ_j < r_j.
  - G6. Reachability: every tile's partner comes earlier in the order, so every tile is reached from (0, 0) on the
    start ray, and s₀ = 262e^{−3iπ/4} lies in G₀.
- **Pass criteria.** G1 to G6 all hold. The counts of pieces and links are reported and compared afterwards with
  A_certify.md §12.4's 566 and 450, which are not required to match, since the meeting sets are counted here in a
  different way.
- **Planted failures, which must each fail.** (P1) Disc (5, 6) is removed. (P2) Row 3's α is set to 0.49 Δφ, so
  consecutive tiles of that row no longer overlap and the links between them break. Both run through the same code.

### 3.2 Results

**The geometry is confirmed. The open tiles cover A₁, each closed tile lies in its open disc, A₁ is also covered by
the discs directly, and every link of lemma G holds. Both planted coverings fail.** The own numbers were committed
(148a63c4) before `lemma6b1_cover.py` and `lemma6b1_check_1e-9.json` were opened. Logs and JSON are in
`solver/proof/review_p2c/` (`p2c_cover_real.log`, `_drop.log`, `_gap.log`), run with
`/Users/nathan/venv-314/bin/python` (mpmath 1.3.0) in 1 to 11 s each.

| check | real covering | P1: disc (5, 6) removed | P2: row 3's α = 0.49 Δφ |
|---|---|---|---|
| G1 data | ok: 12 rows, 178 discs, all certified | ok (177 tiles) | ok |
| G2 tiles in discs | ok, smallest margin r² − d² = 21.4 | ok | ok |
| G3 tiles cover A₁ | ok | **FAIL**: row 5's tiles 5 and 7 do not overlap | **FAIL**: row 3's consecutive tiles do not overlap |
| G4 cells in discs | ok: 8930 cells, none bisected | **FAIL**: a sliver near \|u\| = 133, arg u = −1.162 lies in no disc | ok (the discs are unchanged) |
| G5 gluing | ok: 566 pieces, 450 proven links (388 in spanning trees) | **FAIL**: tile (5, 7) has no partner; the meeting set of tile (6, 5) is not shown connected | **FAIL**, 32 failures: tiles (3, 1) to (3, 17) have no piece with their partner, and 15 tiles of row 4 have meeting sets not shown connected |
| G6 reach, s₀ ∈ G₀ | ok | ok | ok |
| exit | 0 | 1 | 1 |

- The tiles here are exact (a_j = ρ_j − 3r_j/5, α_j = (3/5)(3π/4)/K_j). Lemma G may use any tiles inside the discs,
  so these checks prove the gluing by themselves. Their agreement with the certificate's float tiles is a cross-check.
- G4 is the tile-free route. It covers A₁ with closed polar cells of 2.5 in |u| and 3π/380 in angle, and each is
  proven inside one open disc with no bisection needed. Under P1 it finds the uncovered sliver where disc (5, 6) was,
  which shows that the discs, and not only the tiles, would then fail to cover.
- P1 fails in the same three places the certificate's own control `check --drop=5,6` reports (A_certify.md §12.5):
  tile (5, 7) has no agreement point, tile (6, 5)'s meeting set is disconnected, and (5, 6)'s direction is not
  covered.

### 3.3 The comparison with the certificate

The certificate's check output (`lemma6b1_check_1e-9.json`) reports ok, no failures, 178 tiles, 566 pieces and 450
links. These are the same counts as here, from code that shares nothing with it but the statements of A_certify.md
§12.3 and the stored runs. Its tiles are the same formulas in binary floats (α_j = 0.6 Δφ_j, a_j = ρ_j − 0.6 r_j,
`lemma6b1_cover.py`), which differ from the exact ones here in the last bits. No discrepancy was found.

One wording point, not a discrepancy: PROOF.md §4 and issue #991 describe the annular sector as
0.0624 ≤ |ξ| ≤ 0.2. A₁ = {25 ≤ |u| ≤ 260} is 0.0620 ≤ |ξ| ≤ 0.2, which contains it. G₀ = {|u| > 257} covers the rest
down to |ξ| = 0.06238.

### 3.4 Reproduce

From `solver/proof/review_p2c/`, with python and mpmath:

```
python3 p2c_cover.py --log=p2c_cover_real.log        # PASS, exit 0 (about 2 s)
python3 p2c_cover.py --plant=drop --log=p2c_cover_drop.log   # FAIL, exit 1 (about 11 s)
python3 p2c_cover.py --plant=gap --log=p2c_cover_gap.log     # FAIL, exit 1
```

## 4. Item 2(b): lemma 6b₁'s M = 1 disc certificates, a second implementation

Issue #992. Lemma D (A_certify.md §12.2) certifies, for each of the 178 discs, that y⁺ continues analytically from the
disc's centre to the whole disc, with a bound M on |y − y₀|. This section re-implements that certificate.

### 4.1 Protocol, fixed before the run

- **Independence.** `lemma6b1_disc.py` and `lemma6b1_estimate.py` are not opened. The code
  (`solver/proof/review_p2c/p2c_disc.py`) is written from A_certify.md §12.2's statement of lemma D and from
  §4.4's equations in the u = 1/z variables of §11.4. The only shared things are the inputs: the stored runs, the
  equation's form and coefficients, κ = 100, the order n_j and the radius r_j. The equation is compared with
  `lemma6_usys.SysU.rhs` at random points, the only use of the certificate's code. Seen before this protocol: the
  stored Λ and sup bounds of discs (0, 0) to (0, 4) and (11, 0) to (11, 2) (the first lines of `rows.log` and
  `row_11.log`, and row_00's first record), and A_certify.md §12.4's per-row maxima.
- **Method, own.** The arithmetic is python-flint 0.9 balls (acb) at 192 bits, in code written here.
  - Taylor coefficients: Picard iteration on truncated power series (acb_series), started from the input box, n + 1
    times.
  - Defect: in the form with denominators cleared, d̃ = u^m (p′ − F(u, p)) with m = 1 for P and V and m = 2 for C. It
    is an exact polynomial in τ (acb_poly products), so no expansion of 1/u with a remainder is needed. Its coefficients
    below order n must contain 0, and |d(τ)| ≤ |τ|ⁿ Δ̃/(|c| − r)^m with Δ̃ = Σ_{k≥n} |d̃_k| r^{k−n}.
  - Lipschitz matrix: forward-mode derivatives (series of length 2) of F over the box B, the z-ball 1/(c + disc(r))
    and the ω-ball.
  - Check: lemma D's contraction with Perron weights, Λ = r/(n + 2) · max_i Σ_j ω_i L_ij/ω_j < 1,
    ρ = 2F₀/(1 − Λ), and b_j ≥ ρ r^{n+1}/ω_j, iterated with B = Y₀ + disc(M⁰ + b) until it holds. M_j = M⁰_j + b_j.
- **Inputs.**
  - The 12 discs on the start ray (k = 0) use the stored row-start boxes (`lemma6b1_runs/ray.json`, `starts`), exactly.
    They include the corners (0, 0) and (11, 0) and the disc with the largest stored Λ, (11, 0).
  - The 166 arc discs have no stored box. Their boxes are reconstructed by this review: its own high-precision,
    non-rigorous integration along the arc from the stored row-start box's midpoint, inflated to 4 times the stored
    box radius plus 10⁻¹⁵. A certificate there covers lemma D's computation on that box. It covers the certificate's
    box only if that box lies inside, which is assumed, not proven. The integrator is first checked against the stored
    ray boxes: from s₀ along the ray to s₁, its value must lie within the stored box at s₁.
- **Sample, then all.** First the 12 ray discs, all of row 11 (the smallest margins), and the real-axis corner discs
  (0, 24) and (11, 6). Then all 178 if a disc costs under 30 s.
- **Pass criteria.** Every disc certified (Λ < 1, the vanishing orders hold, b closes). The margins (Λ and max_j M_j)
  are recorded and committed before the stored ones are read in full, then compared.
- **Controls, which must each fail.**
  - (K1) A too-large disc: disc (11, 0)'s stored input with radius 16. The branch point u* = 9.6746e^{−2.2043i}
    (A_certify.md §12.1) lies at distance about 15.4 from its centre (24.94e^{−3πi/4}), so it is inside.
  - (K2) The sign mutation: the defect computed with the fast term's sign flipped (V_u = +V/2 + …), while the Taylor
    coefficients use the true equation, on the 12 ray discs. Every certificate must fail.
- **Planted checks, which must pass.** The equation against `SysU.rhs` (relative 10⁻⁴⁰ at 10 random points), and the
  integrator against the stored ray box at s₁.

### 4.2 Results

The own numbers were committed (ac394431) before the stored per-disc margins were read for the comparison (§4.3).
The logs and records named below are in the raw-data repository's folder `I992-mac/` (ccf0c978).
The work paused there at the coordinator's word on 2026-11-19 and resumed the same day.

- **Planted checks pass.** The equation matches `SysU.rhs` at 10 random points to a relative 3.5×10⁻⁵⁸ (`--checkeq`).
  The integrator lands inside each stored ray box from s_j to s_{j+1}, at deviations of 9.6×10⁻²⁴ to 1.3×10⁻²⁰
  against box radii of 2×10⁻⁹ to 8×10⁻⁸ (`p2c_disc_checkint.log`). The first run of this check, before the series-cap
  fix below, had deviations up to 1.7×10⁻⁹ and passed too (`p2c_disc_checkint_devel.log`).
- **All 178 discs, protocol inputs: 177 certified** (`p2c_disc_all.log`, 511 s).
  - All 12 start-ray discs, with exact stored inputs, are certified. Their Λ are 0.1699 for (0, 0) and 0.4397 for
    (11, 0).
  - **Disc (11, 1) is not certified (Λ = 1.494)**, on its reconstructed box (4 × the stored radius 1.0×10⁻⁶).
- **Located.** It is input size, not a certificate error.
  - The reconstructed input at (6, 7) is y⁺: three integration paths agree to 10⁻²².
  - This implementation's Picard iteration on ball series amplifies the input box's radius more than the certificate
    does. On (6, 7) a box of 10⁻¹² gives max M⁰ = 0.88, and the protocol's 4 × box radius gives 5.08.
  - Rerunning (11, 1) at 0, 1, 2 and 3 times the stored radius certifies it with Λ = 0.393, 0.453, 0.541 and 0.674
    (`p2c_disc_diag_11_1.log`, outside the protocol).
- **Controls fail as they must.** K1, disc (11, 0) at radius 16 with u* inside, gives Λ = 4.7×10⁸. K2, the sign
  mutation, fails all 12 ray discs at order 0 of the V defect.
- **Development fixes**, found on discs (0, 0) and (11, 0) before the full run, whose stored Λ and sup had been seen
  (§4.1):
  - python-flint's series cap, 10 by default, which truncated the Taylor series;
  - the weight orientation, ω_i = 1/v_i;
  - the z-ball, which now uses lemma D's own enclosure 1/c + disc(r/(|c|(|c| − r))). python-flint's inverse of the
    box was 8 times looser.
- **Disc (11, 1)** is finished in §4.4, and the comparison is in §4.3.

### 4.3 The comparison with the certificate

`p2c_disc_compare.py` reads the stored per-disc Λ, sup (the bound M) and box radius from `lemma6b1_runs/row_XX.json`
and sets them beside this review's (`p2c_disc_compare.log`).

- **Same inputs, same margins.** On the 12 start-ray discs the input is the stored box itself. Λ agrees to at most
  5.6×10⁻⁶ relative and M to at most 3.1×10⁻¹¹ on rows 0 to 10. On (11, 0) both are larger here by 1.6×10⁻³ (Λ 0.43968
  against 0.43897, M 15.489 against 15.469). That is the input-size effect of §4.2 on the stored box of 7.9×10⁻⁸
  (attributed, not proven).
- **Arc discs.** Their inputs here are larger than the certificate's: 4 times (protocol) or 2 times (§4.4) the stored
  radius, centred on this review's midpoint. Λ agrees to 0.2% on rows 0 to 10 at both sizes. M agrees to 0.3% on
  rows 0 to 3 and 7 to 10. On rows 4 to 6 and 11 it is larger, and more so at 4 times than at 2 times (row 4 agrees
  at 2 times):

| row | max Λ, stored | here, 4× | here, 2× | max M, stored | here, 4× | here, 2× |
|---|---|---|---|---|---|---|
| 4 | 0.1793 | 0.1793 | 0.1793 | 0.4023 | 0.4347 | 0.4023 |
| 5 | 0.1833 | 0.1833 | 0.1833 | 0.6173 | 1.19 | 0.6372 |
| 6 | 0.1909 | 0.1910 | 0.1909 | 1.067 | 5.081 | 2.614 |
| 11 | 0.4390 | 0.6482 (6 of 7) | 0.5410 | 15.47 | 84.45 (6 of 7) | 43.01 |

- **The stored files against A_certify.md §12.4.** The row maxima of Λ, box radius and sup in the stored files
  round to the table's entries (for example row 11: 0.4390, 1.77×10⁻⁵, 15.47 against 0.439, 1.8×10⁻⁵, 15.5).

### 4.4 Disc (11, 1)

- **At the protocol's input** (4 × its stored box radius 1.024×10⁻⁶, plus 10⁻¹⁵) it is not certified: Λ = 1.494.
- **Cause: the input box.** The bound M grows by 9.85×10⁶ per unit of input radius, between 0 and 1 times the stored
  radius (`p2c_disc_11_1_growth.log`). The growth allowed by the Lipschitz bound over the disc,
  exp((n + 2)Λ) at the thin input, is 1.49×10⁷.
  - So the growth comes from the Lipschitz-based bound, not from the ball series alone.
  - A centred (Gronwall) form would carry the same factor. On the 4.1×10⁻⁶ box it would allow a drift of about 60,
    so it was not pursued.
- **The input that is needed.** The certificate's box at (11, 1) contains y⁺(c) and has radius at most 1.024×10⁻⁶
  (A_certify.md §12.4: the Lohner box at the centre, the input of lemma D).
  - It therefore lies inside this review's midpoint ± (2 × 1.024×10⁻⁶ + |midpoint − y⁺(c)|) on each axis.
  - The midpoint agrees with y⁺(c) to 10⁻²² by three paths. That is the protocol's non-rigorous assumption, and its
    10⁻¹⁵ covers it.
  - So 2 times the stored radius plus 10⁻¹⁵ contains the certificate's box. The 4 times of §4.1 was a margin chosen
    beforehand, not a need.
- **At 2 times, all 178 discs are certified** (`p2c_disc_all_infl2.log`, 212 s). Disc (11, 1) has Λ = 0.541 and max
  M = 43.0, against the stored 0.418 and 14.6.

**Status.** The protocol's inputs certify 177 of 178 discs. The smallest inputs that contain the certificate's boxes,
under the same assumption, certify 178 of 178, and both controls fail.
- **The 12 start-ray discs** are confirmed outright, on the stored inputs.
- **The 166 arc discs:** the review covers lemma D's computation on boxes assumed to contain the certificate's. That
  assumption, the midpoint's accuracy, is not proven (§4.1).
- **Versions:** python-flint 0.9.0 and FLINT 3.6.0.

### 4.5 Reproduce

From `solver/proof/review_p2c/`, with python-flint 0.9.0, and the raw-data repository cloned beside this checkout
(`git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw` from the checkout's root). The
records go to a task folder there, given by `--out`; `I992-mac/` holds this review's.

```
RAW=../../../../choptuik-large-d-raw/I992-mac
python3 p2c_disc.py --checkeq                                  # PASS, exit 0
python3 p2c_disc.py --checkint > $RAW/p2c_disc_checkint.log    # PASS, exit 0
python3 p2c_disc.py --discs=all --out=$RAW > $RAW/p2c_disc_all.log    # 177 of 178, exit 1 (about 510 s)
python3 p2c_disc.py --discs=all --infl=2 --tag=all_infl2 --out=$RAW > $RAW/p2c_disc_all_infl2.log   # 178 of 178, exit 0
python3 p2c_disc.py --discs=11:1 --infl=0 --tag=diag_11_1_infl0 --out=$RAW   # and --infl=1, 2, 3 (tags ..._infl1, 2, 3)
python3 p2c_disc.py --discs=11:0 --radius=16 --out=$RAW > $RAW/p2c_disc_K1_toolarge.log   # K1: not certified, exit 1
python3 p2c_disc.py --discs=ray --mutate=sign --out=$RAW > $RAW/p2c_disc_K2_sign.log      # K2: 0 of 12, exit 1
python3 p2c_disc_compare.py $RAW/p2c_disc_all.jsonl $RAW/p2c_disc_all_infl2.jsonl > $RAW/p2c_disc_compare.log
python3 p2c_disc_11_1_growth.py $RAW > $RAW/p2c_disc_11_1_growth.log
```

Rerun on 2026-12-17 (python-flint 0.9.0, FLINT 3.6.0), after `p2c_disc.py` took its maxima of Λ and F₀ by their upper
ends (Python's `max` on overlapping balls can return a smaller one; the M = 3 review found the pattern, §10.4 item 5):
the verdicts are the stored ones (177 of 178, and 178 of 178 inflated). The code before and after that change gives the
same numbers today. Both differ from the stored records of `I992-mac/` in Λ at 162 of 178 discs (160 inflated), by at
most 7.4×10⁻⁷ relative, in both directions, so something else has changed since those records were made. That is not
traced. Records and `compare.py`: raw `I354-mac/m1_rerun/` (8b1b53fef).

## 5. Item 3: (H8), B8's continuation turned into B5(1)'s data, checked independently

Issue #1017. (H8)(ii) (B8_constants.md §8.2–8.3) bounds W = Y⁺_out − Z⁺_in on the inner arc |x| = n^γ in B5's
variables, |W_P| ≤ δ_P/n, |W_Φ| ≤ δ_Φn^{−2+2γ}, |W_C| ≤ δ_C/n, |W_ϑ| ≤ δ_ϑ/n, for every n ≥ e^{73.89} and every
parameter in the box. B8 gives δ = (8.3×10⁻⁵, 79.04, 3.232, 6.464) (§8.3, rounded up), B_chain.md §4 the same as
(8.2×10⁻⁵, 79.03, 3.231, 6.463), and δ_Φ = 122.31 for the normalization offset d₀ = 10⁷. This section recomputes them.

### 5.1 Protocol, fixed before the run

- **Independence.** `b8m_h8.py` and its logs are not opened until this review's numbers are committed. Nor are
  `b8m_formal.py`, `b8m_atoms.py`, `b8m_bounds.py` and `b8_alg.py`. The code (`solver/proof/review_p2c/p2c_h8.py`) is
  written from B8_constants.md §1.2's reduced system, §2's statement of the series and §8.2's formulas.
  - **Shared inputs:** the certified h for d₀ = 0 and 10⁷ (the `hyp` entries of `b8m_scan_K4_box.log` and
    `b8m_scan_K4_d0_1e7.log`, item 4's output), lemma S's η bound (5.5×10⁻⁷ for v at |z| = 0.0085, scaling as |z|¹²,
    from `b5_bounds_k0.3_Z0.0085.log`), K = 4, γ = 0.3, ln n₀ = 73.89, ω∞ = 2π/1.64389375, and the parameter box
    (A, ω/ω∞) ∈ (2.5421480475, 0.7769940136) + 2×10⁻⁶(1 + i)[−1, 1]² (B8_constants.md §8.4, item 3).
  - **Seen before this protocol:** B8_constants.md §0, §1–8 (the h, the atom table of §3, the (R), (T), η table of §8.3
    with its leading coefficients) and B_chain.md §4's d₀ table.
- **Method, own.** Arithmetic is mpmath complex intervals (iv) at 256 bits, not python-flint.
  - **Series.** The reduced system is solved as a double series in (ε, z) with z = x²/n. In these variables it is
    regular in ε: the ε⁰ part is the inner system, and Z^K is the part with a + j ≤ K for monomials ε^a z^j.
    The gauge is c^K = 1 at x = 1, that is at z = ε, and V(0) = [c(0)2F] at every order.
  - **T.** Z^K is converted exactly to (P, Φ, C, ϑ), with C⁻¹ and 1/(1 − ε) as series with bounded tails. The ε⁰ part
    of the full series converted the same way is Z_in. The difference T − Z_in is bounded monomial by monomial on the
    arc, where |ε^a z^j| = n^{−a−0.4j}.
    - The structural zeros are imposed. These are the ε⁰ terms up to z^K, by Lemma F.3, and P's z⁰ terms at ε ≥ 1,
      since P(0) = 2F at every order.
    - The inner tail K < j ≤ 30 comes from the same solver. η is added as stated.
  - **R.** W^R is bounded from h on the arc: X = 1 + n^γ, ρ = X²/n, w₁ = ρ^{K+1}, w = θρ^{K+1}. P, C and ϑ follow by
    §8.2's formulas.
    - Φ needs xR'. xR_V' = ΩR_S and xR_c' = [R_cβ] + [c^KR_β] − ρ₄ are used as stated.
    - xR_S' is this review's own route, not Lemma R's G₁ and W₂ decomposition. It is the mean-value bound of
      D⁻¹(AS − x²BV) between Z^K and Z^K + R over the ball of R, plus Z^K's own residual xS^K' − D^{K,−1}(…), each
      bounded on the arc. R_β = R̂_β + qR_S takes q's bound from its definition in Lemma R.
  - **All n ≥ n₀.** Every term is n^{−e} times a constant with e ≥ 0, so it is evaluated at n₀. A term with e < 0
    stops the run.
- **Pass criteria.**
  - **(P1)** At the box centre, the leading coefficients agree with B8's printed values to all their digits:
    Φ_{±1} at εz, −15.714 ± 74.930i; C at ε, −3.2313 and −1.6156; ϑ at ε, −6.4625 and −3.2313. The inner series also
    agrees with Theorem A's `series_arb.py` (not B8's code) to 10⁻⁴⁰ relative, and the series' residual in the
    reduced system has the orders of Lemma F.2.
  - **(P2)** This review's δ, as rigorous upper bounds over the box for all n ≥ n₀, is at most
    δ_ref = (1, 200, 10, 20).
  - **(P3)** After the own numbers are committed, they are compared with `b8m_h8`'s logs.
    - The T parts of δ_Φ, δ_C and δ_ϑ must agree to 10⁻³ relative.
    - The R parts of P, C and ϑ, which use the same formulas, must agree to 10⁻² relative.
    - The R part of Φ comes by another route. It is reported against B8's 2.46, and a difference of more than a factor
      10 either way is investigated.
    - δ_P is expected to be far below B8's 8.3×10⁻⁵, because B8's value is the width of a ball whose centre is
      exactly 0.
  - **(P4)** At d₀ = 10⁷, with its h, δ_Φ is reported against 122.31, under (P3)'s rule for Φ.
- **Controls, which must each fail.**
  - **(K1)** The planted perturbation: A scaled by 1 + 10⁻³ in the series. (P1) must fail by more than its rounding.
  - **(K2)** h_S scaled by 1 + 10⁻³. (P3)'s comparison of the R part of P must flag it. This is valid only if the
    unperturbed agreement is better than 10⁻³, which is recorded.
  - **(K3)** The sign control: the series solved with the sign of the x²Ω term of A flipped, while the residual check
    uses the true system. The residual orders of (P1) must fail.
- **Output.** The logs and records go to the raw-data repository as `I1017-mac/`. The code, and this section, stay in
  the branch.

### 5.2 Results (own numbers, committed before the comparison)

The logs and records are in the raw-data repository's folder `I1017-mac/` (b5deb210). The code is `p2c_h8.py` at
1506f53f, run with mpmath 256-bit intervals.

- **(P1) passes.**
  - The series Z^K solves the reduced system on a + j ≤ 4, with residual coefficients at most 3.8×10⁻⁶⁵ at the box
    centre. The lowest nonzero residual grade is 5 for S, β and c.
  - The leading coefficients at the centre are Φ_{±1} = −15.71416905 ± 74.93015179i at εz (modulus 76.56019), C at ε
    −3.231258348 and −1.615629174 (that is −A²/2 and −A²/4), and ϑ at ε −6.462516695 and −3.231258348. They agree with
    B8_constants.md §8.2's printed digits. P's ε z⁰ coefficient is 0, and its εz coefficient is half of Φ's.
  - The inner series, c and P to z³⁰, agrees with `series_arb.py` to 1.4×10⁻⁶⁵ relative, with every ball overlapping.
    The bar was 10⁻⁴⁰.
  - Over the box, Z^K's ε⁰ part equals the inner series to z⁴, as Lemma F.3 states. At the centre the structural zeros
    removed are at most 4×10⁻⁶⁷.
- **(P2) passes**, for every n ≥ e^{73.89} over the box:

| | series (T) | remainder (R) | η | δ | δ_ref |
|---|---|---|---|---|---|
| P | 5.59×10⁻¹² | 7.75×10⁻²⁶ | 4.4×10⁻¹⁰⁴ | 5.59×10⁻¹² | 1 |
| Φ | 76.5792 | 2.463 | 3×10⁻⁸⁹ | 79.0419 | 200 |
| C | 3.23126 | 1.35×10⁻²⁷ | 7.6×10⁻¹¹⁵ | 3.23126 | 10 |
| ϑ | 6.4634 | 3.44×10⁻¹⁴ | 0 | 6.4634 | 20 |

  - **Φ's remainder** (2.463) is almost all the main term D⁻¹C²R_S (2.395). The series' residual r_S adds 0.068, from
    its ε⁰z⁵ term (τ²⁰); ‖q‖ ≤ 7.4×10⁻¹³.
  - **δ_P** is the εz term φ₁/2 · n₀^{−0.4}, since the ε z⁰ coefficient is 0.
  - **At the box centre** (`--point`): δ_Φ = 79.0226 (T 76.5602, R 2.462), δ_C = 3.23126 and δ_ϑ = 6.46252. So the
    box widens Φ's T by 0.019 here.
- **(P4).** At d₀ = 10⁷, with that run's h, R_Φ = 45.74 and δ_Φ = 122.32. The other δ are unchanged, and the R parts
  are R_P = 2.29×10⁻²⁴, R_C = 1.04×10⁻²⁵ and R_ϑ = 6.29×10⁻¹³.
- **Controls.**
  - **K1** (A × (1 + 10⁻³)) fails (P1) on B8's digits, with exit 1.
  - **K3** (the x²Ω sign flipped in the solver) fails the residual orders (5.8×10³ on a + j ≤ 4) and the comparison
    with `series_arb.py`, with exit 1.
  - **K2** (h_S × (1 + 10⁻³)) moves R_P from 7.747×10⁻²⁶ to 7.753×10⁻²⁶, that is by 7.7×10⁻⁴, and δ_Φ by 2.4×10⁻³. Its
    reading is in §5.3.
- **Development fix** (before these runs): the S update first subtracted G's (1 − ε)C²S term after adding it, so the
  interval widths doubled at every Picard step. Over the box Φ's leading ball was 87 wide. G's rest is now computed
  directly.
- **Harness fix:** a first comparison with `series_arb.py` built its inputs at 53 bits, before raising flint's
  precision, and so differed at 10⁻¹⁰. At 256 bits the difference is 1.4×10⁻⁶⁵.

### 5.3 The comparison with `b8m_h8.py`'s logs

`p2c_h8_compare.py` reads this review's records and B8's logs (`b8m_h8_K4_L73.89.log`, `b8m_h8_K4_L73.89_d0_1e7.log` and
`b8m_h8_centre.log`), opened only after §5.2 was committed (`I1017-mac/logs/compare.log`).

| | here | `b8m_h8` | relative | bar |
|---|---|---|---|---|
| T of Φ | 76.5792 | 76.5684 | 1.4×10⁻⁴ | 10⁻³, pass |
| T of C | 3.2312634 | 3.2312634 | 1.4×10⁻⁹ | 10⁻³, pass |
| T of ϑ | 6.4634016 | 6.4631590 | 3.8×10⁻⁵ | 10⁻³, pass |
| R of P | 7.7474365×10⁻²⁶ | 7.7474365×10⁻²⁶ | 2.6×10⁻¹⁰ | 10⁻², pass |
| R of C | 1.3538021×10⁻²⁷ | 1.3538021×10⁻²⁷ | 2.9×10⁻¹⁷ | 10⁻², pass |
| R of ϑ | 3.4352230×10⁻¹⁴ | 3.4352230×10⁻¹⁴ | 2.4×10⁻¹⁰ | 10⁻², pass |
| R of Φ (another route) | 2.46266 | 2.46251 | 6.2×10⁻⁵ | factor 10, pass |
| δ_Φ at d₀ = 10⁷ (P4) | 122.3203 | 122.3093 | 9.0×10⁻⁵ | reported |
| R of Φ at d₀ = 10⁷ | 45.74109 | 45.74093 | 3.3×10⁻⁶ | factor 10, pass |

- **At the box centre**, this review's T parts equal `b8m_h8_centre.log`'s in all six printed digits: P 5.58426×10⁻¹²,
  Φ 76.5602, C 3.23126 and ϑ 6.46252.
  - Over the box, Φ's T differs by 1.4×10⁻⁴. That is the width of the coefficient balls over the box, 0.019 here
    against 0.008 in B8.
- **δ_P.** B8's 8.2255×10⁻⁵ is the width of the ball of P's ε z⁰ coefficient, which is exactly 0 (P(0) = 2F). With
  that zero imposed, δ_P = 5.59×10⁻¹², the εz term. B8's bound is valid, only loose.
- **R of Φ** comes by this review's route, the mean value of the S-equation plus Z^K's residual, not Lemma R's G₁ and
  W₂. It agrees with B8's to 6.2×10⁻⁵. Here it is almost all the main term D⁻¹C²R_S, 2.395 of 2.463 (§5.2).
- **K2 is not flagged at the protocol's bar.** h_S × (1 + 10⁻³) moves R_P by 6.6×10⁻⁴ relative to B8's, against an
  unperturbed agreement of 2.6×10⁻¹⁰. The bar of 10⁻² set in §5.1 is too loose to catch it. Any bar between the two
  would catch it. This is a defect of the protocol, recorded rather than corrected after the fact: as run, K2 did not
  fire.

### 5.4 Discrepancies (reported, not fixed)

- **B_chain.md rounds δ down.** §3.2 and §4's table quote δ = (8.2×10⁻⁵, 79.03, 3.231, 6.463) for d₀ = 0. The certified
  bounds are (8.2255×10⁻⁵, 79.0309, 3.231263, 6.463159), so every entry is below its bound. Upper bounds are rounded
  up, as B8_constants.md §8.3 does: (8.3×10⁻⁵, 79.04, 3.232, 6.464).
  - x_Φ = (39784, 38776) is the superposition for these data (B_chain.md §3.2). If it was computed from the
    rounded-down values, it belongs to slightly smaller data, and needs a rerun with the rounded-up δ.
  - The d₀ = 10⁶ and 10⁷ entries (82.18 and 122.31) are rounded up correctly.
- **η of C.** B8_constants.md §8.2 states that lemma S's η scales as |z|¹³ for c. `b8m_h8`'s η for C, 4.4×10⁻¹⁰⁴,
  equals its η for P, which is |z|¹². That is conservative and immaterial: 7.6×10⁻¹¹⁵ here with |z|¹³.

**Status.** (H8)(ii)'s δ, for every n ≥ e^{73.89} over the box, is confirmed by an independent computation. It shares
with B8 only the certified h, lemma S's η bound, the parameter box and the hand-proved lemmas (Lemma F, the formulas of
§1.2 and §8.2). The two agree, and both lie within δ_ref. Its series is checked independently against Theorem A's
`series_arb.py`. Versions: mpmath (iv) at 256 bits, and python-flint 0.9.0 only for `series_arb.py`.

### 5.5 Reproduce

From `solver/proof/review_p2c/`, with the raw-data repository cloned beside this checkout (§4.5):

```
RAW=../../../../choptuik-large-d-raw/I1017-mac
python3 p2c_h8.py --centre                       # (P1) PASS, exit 0
python3 p2c_h8.py --centre --mutate=A            # K1: FAIL, exit 1
python3 p2c_h8.py --centre --mutate=sign         # K3: FAIL, exit 1
python3 p2c_h8.py --out=$RAW                     # (P2) PASS, exit 0 (about 50 s)
python3 p2c_h8.py --point --out=$RAW             # the same at the box centre
python3 p2c_h8.py --d0=1e7 --out=$RAW            # (P4)
python3 p2c_h8.py --mutate=hS --out=$RAW         # K2
python3 p2c_h8_compare.py $RAW > $RAW/logs/compare.log   # (P3, P4) PASS, exit 0
```

`$RAW/run.sh` runs the first seven with their logs.

## 6. Item 5: B5(1), the inner fixed point, checked independently

Issue #1019. Lemma B5(1) (B5_inner.md §§2–5) bounds W = Y⁺_out − Z⁺_in on the working domain by |W_j| ≤ x_j m_j/n, given
(H8). The bound comes from a super-solution b + Lx < x of a 10 × 10 system whose constants are suprema over the sector
Σ_Z = {0 < |t| ≤ Z, 0 ≤ arg t ≤ π/2 + κ} (κ = 0.3, Z = 0.0085). This section first settles whether B5's data cover
(H8)'s certified δ (§6.0), then recomputes the lemma's constants and super-solutions.

### 6.0 The δ question (answered first, `I1019-mac/delta/`, d80a66c2)

- `b5_threshold.py`'s DELTA0 = (0, 76.56, 3.23125, 6.46251) is B5's own leading O(1/n) coefficients of W at the box
  centre, from `b5_data.log`. That is |φ₁|, |[F²]| and 2|[F²]|, without B8's remainder, the box spread or η, so it is
  not (H8)'s δ. Its label "upper values" is wrong: each entry is below the exact coefficient (76.56019, 3.2312583,
  6.4625167, §5.2). It feeds only that script's superseded estimate and B5_inner.md §5.2's illustration.
- The chain's x_Φ and C_E come from `b5_jump.py`, which reads the certified δ from `b8m_h8_K4_L73.89.log` at full
  precision. Rerun as stored, it reproduces `b5_jump.log`: x_Φ = (39784.4, 38775.8), C_E = 2.532366×10³³. With
  B8_constants.md §8.3's rounded-up δ (8.3×10⁻⁵, 79.04, 3.232, 6.464) the result is x_Φ = (39789.7, 38781.0), C_E =
  2.532706×10³³. So the stored values stand.

### 6.1 Protocol, fixed before the run

- **Independence.** `b5_bounds.py`, `b5_formulas.py`, `b5_numeric.py`, `b5_system.py`, `b5_data.py` and their logs are
  not opened until this review's numbers are committed. The code (`solver/proof/review_p2c/p2c_b5.py`) is written from
  B5_inner.md §§1–4.
  - **Shared inputs:** κ, Z, κ₁ = 0.6, γ = 0.3, ln n₀ = 73.89, δ_ref = (1, 200, 10, 20), the parameter box (§5.1:
    centre ± 2×10⁻⁶ real, ± 10⁻⁶ imaginary), and lemma S's certified η bound at |z| = 0.0085 (B5_inner.md §5.1: p
    2.7×10⁻⁸, v 5.5×10⁻⁷, c 6.5×10⁻¹¹, weight exponent k = 12).
  - **Seen before:** B5_inner.md in full, `b5_threshold.py`, `b5_jump.py` and their logs (§6.0), and the stored
    super-solutions of §5.2.
- **Method, own.** mpmath complex intervals at 256 bits, not python-flint.
  - **Inner solution.** The inner series to z³⁰ comes from #1017's solver (ε⁰ part of B8's reduced system, checked
    there against `series_arb.py` to 10⁻⁶⁵), converted to (P, Φ, C, Q). η enters as stated, through its weighted bound.
  - **Model.** Lemma 1's system and the Φ- and ϑ-rates of §1.3 are coded from the note. They are checked at random
    complex states against B8's reduced system of #1017 (another statement of the same M-model): the same solution,
    rates converted.
  - **G⁰ and the Jacobian blocks** by forward-mode derivatives of my own G⁰. The sup over Σ_Z is taken on my own cells,
    polar cells with the series evaluated in intervals plus η.
  - **R_Φ** from the ε-expansion of f^ε_Φ − f^0_Φ on the inner series, computed as a series in (ε/z, z), not from
    Lemma 3's formula. Lemma 3's claim, that the ε/z² term cancels, is then a check. The tail in τ = ε/t ≤ τ₀ is bounded
    separately. R_C, T_F and Λ_ϑ follow §4's definitions, and the ε-parts ℓ_j follow §4's Schwarz–Cauchy bound with my
    own G.
  - **L** is assembled per §4's table. Super-solutions are found by iterating x ← (b + Lx)(1 + margin) and certified by
    b + Lx < x in intervals. This is done for the forcing, unit data, δ_ref and (H8)'s rounded-up δ.
- **Pass criteria.**
  - **(P1)** Lemma 1 agrees with B8's reduced system to 10⁻⁴⁰ relative at 10 random states. G⁰ equals the ε → 0 limit
    of my exact Φ-rate minus Φ/(2z²) to 10⁻⁴⁰. The ε/z² part of r_Φ on the inner series vanishes to 10⁻⁴⁰ at the
    centre. The value at t → 0, R(0), agrees with B5_inner.md §2's 35.18 to its digits.
  - **(P2)** With my constants, the super-solution for δ_ref is certified (b + Lx < x strictly), max x ≤ 10¹², and the
    Perron-weighted norm of L is below 1.
  - **(P3)** After my numbers are committed, they are compared with `b5_bounds_k0.3_Z0.0085.log`: L's largest entries,
    the norm Λ, R_Φ, R_C, T_F and every super-solution. These are upper bounds by different cells, so the reading is a
    ratio. A ratio outside [1/3, 3] is investigated, and a ratio inside is reported as is.
- **Controls, each with a bar that its mutation crosses by a wide margin.**
  - **(K1) Off the solution.** The inner series is perturbed by A × (1 + 10⁻³) in Y_in only, the model keeping A. Lemma
    3's cancellation then fails, so |t r_Φ/ε| grows like 1/|t|. The check, max over |t| = 10⁻⁶ Z of |t r_Φ/ε| at most
    3 × its max at |t| = Z, must fail. On the solution the two are within a few tens of percent.
  - **(K2) Term control.** G⁰ without its 𝒞ℬ₀P/(2z) term. The (P1) check of G⁰ against the limit of the exact rate
    (bar 10⁻⁴⁰) must fail.
  - **(K3) The contraction must be able to fail.** The Φ ← C block of L is scaled by 1.5. The super-solution for δ_ref
    must then not be certified, because the norm is above 1.
- **Output.** The logs and records go to the raw-data repository as `I1019-mac/b5/`. The code, and this section, stay in
  the branch.

### 6.2 Results (own numbers, committed before the comparison)

The logs and records are in `I1019-mac/b5/` (09c7f920). The code is `p2c_b5.py` at 5f58c30b, and d3d9cdef for the box
rerun. It uses mpmath 256-bit intervals.

- **(P1) passes.**
  - Lemma 1 agrees with B8's reduced system to 2.8×10⁻⁷⁷. So B5_inner.md and B8_constants.md state the same M-model,
    each coded from its own note.
  - §1.3's Φ_z equals the total derivative along the flow to 4.0×10⁻⁴⁹, and G⁰ equals the ε → 0 limit to 6.0×10⁻⁶⁸.
  - On the inner series, z²(f^ε − f⁰) as a series in (τ, z) has vanishing τ⁰ part (8.8×10⁻⁶⁰ relative) and vanishing
    z⁰, z¹ parts at every τ order (3.5×10⁻⁷⁵): Lemma 3's cancellation.
  - R(0) = 35.1835.
  - Lemma 3's formula, coded from the note, agrees with that ε-series to 1.9×10⁻⁴⁹ at interior points. It is
    therefore used for R_Φ on the cells.
- **(P2) passes**, over the box, for every n ≥ e^{73.89}. The run uses 3073 polar cells: 32 uniform radial bins on
  [0.1Z, Z], 16 geometric bins below, 64 angular bins and an origin box. The bootstrap ball is included, with a priori
  radius x ≤ 10¹².

| constant | here (box) | B5_inner.md §5.2, certified | §5.2, double precision (not rigorous) |
|---|---|---|---|
| L, Φ₋₁ ← C₀ | 245.7 | 278 | 237 |
| L, Φ₊₁ ← C₀ | 199.5 | 235 | 196 |
| L, Φ₊₁ ← C₂ | 144.0 | 173 | 137 |
| L, Φ ← P | 98.0 | 101 | 97 |
| Perron-weighted norm of L | 0.9410 | 0.9664 | 0.937 |
| R_Φ | 49.58 | 91.6 | 32–40; 35.18 at z → 0 |
| R_C | 3.345 | 3.43 | 3.23 at z → 0 |
| T_F | 3.934 | 4.15 | |
| ε-parts ℓ_j | ≤ 5.0×10⁻¹⁴ | ≤ 7.6×10⁻¹⁴ | |

  Every bound here lies between B5's double-precision samples and its certified bounds.

  The super-solutions are all certified (b + Lx < x), with the maximum over harmonics shown:

| right-hand side | x_P | x_Φ | x_C | x_ϑ |
|---|---|---|---|---|
| forcing only | 16.07 | 3782 | 0.435 | 7.87 |
| unit data in P | 7.135 | 1444 | 0.163 | 10⁻⁸ |
| unit data in Φ | 0.0438 | 10.30 | 0.0010 | 10⁻⁸ |
| unit data in C | 17.70 | 4164 | 1.464 | 10⁻⁸ |
| unit data in ϑ | 0.0789 | 18.55 | 0.0065 | 1.000 |
| δ_ref = (1, 200, 10, 20) | 210.5 | 49297 | 15.57 | 27.87 |
| (H8)'s δ rounded up (8.3×10⁻⁵, 79.04, 3.232, 6.464) | 77.24 | 18174 | 5.288 | 14.33 |

  For (H8)'s δ, x_Φ = (18174.4, 17603.9) for μ = (−1, +1). `b5_jump.py` gives (39789.7, 38781.0) with the same δ
  (§6.0). The two are consistent bounds: this one is tighter by the smaller R_Φ and contraction.
- **Controls.**
  - **K2** (G⁰ without 𝒞ℬ₀P/(2z)) fails its check at 5.5×10⁻³ against 10⁻⁴⁰.
  - **K1 as written** (A × (1 + 10⁻³) in Y_in) is not off the solution. A enters only through P(0) = 2F, so it is
    another solution, and Lemma 3 still holds. It moved R(0) to 35.265 and so failed the R(0) check, not the growth
    check that it was meant to fail. That is a design error of the protocol. **K1b** (Φ + 10⁻³z, B5_inner.md §6's
    kind) is off the solution: Lemma 3's zeros fail at 5×10⁻⁴, and |t r_Φ/ε| reaches 58844 at |t| = 10⁻⁶Z against 43
    at Z.
  - **K3 as written** (Φ ← C × 1.5) did not fire: the norm is 0.955, and δ_ref's super-solution is still certified.
    So did a × 2 supplement (0.964). The Φ ← C loop closes through the small C rows (γZ ≈ 0.03), and the norm is set by
    the Φ ↔ P loop. That is a design error of the protocol: the block was chosen from B5's numbers, not from the loop
    structure. **K3c** (Φ ← P × 2, B5_inner.md §6's own mutation) fires: norm 1.243 (B5 reports 1.27), and no
    positive super-solution, with exit 1.
- **Development fixes**, made before these runs:
  - R_Φ by Lemma 3's formula rather than by the ε-series, whose rigorous tail bound lost the ε-cancellation;
  - the super-solution as (I − L)⁻¹(b + m·1), so that rows without data keep slack;
  - τ₀ = n^{−2γ}, where a first version used n^{−(1−2γ)}, which was only conservative;
  - the box run's centre-only checks.

### 6.3 The comparison with `b5_bounds`

`p2c_b5_compare.py` sets this review's box record beside `b5_bounds_k0.3_Z0.0085.json`, opened after §6.2 was committed
(`I1019-mac/b5/logs/compare.log`).

- **Constants**, as ratios here/b5_bounds: Perron norm 0.974, R_Φ 0.542, R_C 0.977, T_F 0.948, ε-part 0.66. L's largest
  entries are 0.88 (Φ₋₁ ← C₀) to 0.97 (Φ ← P). Every one is inside [1/3, 3].
- **Super-solutions.** Every case is certified on both sides. Inside [1/3, 3]:
  - δ_ref: P 0.54, Φ 0.53, C 0.75–0.81, ϑ 0.96;
  - unit data in P: 0.68–0.71;
  - unit data in C: 0.60–0.90;
  - unit data in ϑ: 0.46–1.00.
- **Ten ratios outside [1/3, 3]**, investigated as the protocol asks:
  - forcing only: P and Φ 0.24–0.25, C 0.17–0.19;
  - unit data in Φ: the C components, 0.22–0.29.

  They are the product of two factors measured separately. One is R_Φ (ratio 0.542). The other is the amplification
  of Φ data through the P ↔ Φ loop (unit-Φ x_Φ ratio 0.436). Their product, 0.237, matches the forcing-only Φ ratio of
  0.247. The C components follow through the C ← P coupling. Both computations are upper bounds, and this one is
  tighter. No discrepancy is found.
- **What the tighter bound would give B5(2).** C_E ∝ x_Φ,₋₁ + x_Φ,₊₁ (B_chain.md §3.2). With this review's x_Φ for
  (H8)'s rounded-up δ, C_E would be 1.1533×10³³ = e^{76.128}, against `b5_jump`'s 2.532706×10³³ = e^{76.915}. That
  is not certified by reviewed code, and it is reported for information only.

### 6.4 Discrepancies (reported, not fixed), and status

- **The δ question (§6.0).** `b5_threshold.py`'s DELTA0 is B5's leading data, rounded down despite its label. It is
  not (H8)'s δ. The chain's x_Φ and C_E use the certified δ, so they stand.
- **B5's certified constants are conservative.** They are larger than this review's by factors up to 1.8 (R_Φ), and
  its super-solutions by up to 4 (forcing only). Both are valid bounds.
- **The η bound** is quoted to two digits in B5_inner.md §5.1 (2.7×10⁻⁸, 5.5×10⁻⁷, 6.5×10⁻¹¹). This review inflated
  those values by 10 % rather than read them from `b5_bounds`'s record. Its effect on every constant is below the
  digits shown.
- **Protocol defects of this review**, recorded rather than corrected:
  - K1 was not off the solution.
  - K3 targeted a block that does not set the contraction.
  - Their supplements K1b and K3c, chosen as in B5_inner.md §6, fire.

**Status.** B5(1) for M = 1 is confirmed for every n ≥ e^{73.89} over the box (B8's ±2×10⁻⁶(1 + i), which contains
B5's) by an independent computation. Its constants come out tighter than the certificate's, and its super-solution for
δ_ref is certified (Perron norm 0.941).
- **What it shares** with `b5_bounds`: lemma S's η bound, the parameter box and the statements of B5_inner.md §§1–4.
  Lemma 3's formula is shared, and checked here against an independent ε-expansion to 1.9×10⁻⁴⁹.
- **The inner series** is #1017's, checked against `series_arb.py`.
- **Not done:** this review's code has not itself been reviewed. Versions: mpmath (iv) at 256 bits.

### 6.5 Reproduce

From `solver/proof/review_p2c/`, with the raw-data repository cloned beside this checkout (§4.5):

```
RAW=../../../../choptuik-large-d-raw/I1019-mac/b5
python3 p2c_b5.py --model --phiz                    # stage A, PASS, exit 0
python3 p2c_b5.py --phiz --mutate=G0                # K2: FAIL, exit 1
python3 p2c_b5.py --residual                        # stage B, PASS, exit 0 (about 20 s)
python3 p2c_b5.py --residual --mutate=offphi        # K1b: FAIL, exit 1
python3 p2c_b5.py --sector --box --nr=32 --na=64 --out=$RAW    # stage C over the box, (P2) PASS, exit 0 (about 2 min)
python3 p2c_b5.py --sector --nr=16 --na=32 --mutate=jacP2 --out=$RAW   # K3c: no super-solution, exit 1
python3 p2c_b5_compare.py $RAW > $RAW/logs/compare.log                  # (P3)
```

`$RAW/run_c.sh` runs the stage-C set and the K3 variants. The stage-A and stage-B logs are beside them.

## 7. Item 4: Lemma B8(1)'s bootstrap closure, a second implementation

Issue #1061. **Claim under review** (C_selection.md §13.1, B8_constants.md §§0, 7, 8.4): with K = 4, κ = 0.3, κ₁ = 0.6,
δ = 0.05, the bootstrap P(h) < h of Lemma B8.a closes for ln n₀ ≥ 62 in the gauge c(0) = c^K(0), and for ln n₀ ≥ 73.89
with the normalization offset |c(0) − c^K(0)|₁ ≤ d₀n^{−K−1}, d₀ = 10⁷. Written 2026-11-21 by Claude (Anthropic) under
Nathan Moinvaziri's direction, by a fresh agent that had not worked on B8 or read its derivation sessions. Not reviewed.

### 7.1 Protocol, fixed before the run

- **Independence.**
  - **Read:** B8_constants.md §§0–7 and §8.4 item 1 (the offset), the B8 rows and bullets of C_selection.md §13.1,
    P2b_review.md §§0–1 and 8, B5_inner.md §5.1's parameter box, and this file's §§1–2 and §6.1 for the format.
  - **Seen before the run:** B8_constants.md §3's atom table, §5's kernel numbers at ln n₀ = 73.89 (s_* = 0.1875,
    H_F = 14.04, N_F = 117.5, K_F = 1.763, γ_F = 0.4150), §7.1's table (h and the ratios at ln n₀ = 73.89, 70, 66, 62)
    and §7.2.
  - **Not opened** until this review's numbers are committed: `b8_alg.py`, `b8m_bounds.py`, `b8m_scan.py`,
    `b8m_formal.py`, `b8m_atoms.py`, `b8m_h8.py`, `b8m_identities.py`, their logs, the `review_p2b/` code and
    `review_p2c/p2c_h8.py`. The box centre and the series' gauge were taken by `grep` (A* = 2.5421480475,
    w* = 0.7769940136 in `fixed_point.py`).
- **Shared with the certificate.** The statements: the model and its reduced form (§§1.1–1.2), the description of the
  order-by-order recursion and its gauge (§2), Lemma W's norms, Lemma R's identities (§4), Lemma K (§5), the map P of
  Lemma B8.a with its regions and paths (§§1.3, 6), and the offset's P_V + 2|F|₁d₀, P_c + d₀ (§8.4). The settings:
  K, κ, κ₁, δ, x_F = 20, the box (A, ω/ω∞) ∈ (A*, w*) ± 2×10⁻⁶(1 + i), ω∞ = 2π/1.64389375, d₀ = 10⁷ and, for 𝒟′_n,
  Z_B = 0.0085.
- **Method, own** (`solver/proof/review_p2c/p2c_b8_series.py`, `p2c_b8_alg.py`, `p2c_b8_boot.py`; python-flint 0.9.0,
  FLINT 3.6.0, arb/acb at 256 bits).
  - **Series and atoms.** My own recursion for Z_k (k ≤ 4), derived from the reduced system, in acb balls over the box.
    The residuals τ_D, τ_v, τ_b, ρ₄ and the K-only combinations (ρ₂ det C, ρ₃ det C², η̃ det C, ℓ det C²/x², Γ as an
    exact quotient) are exact polynomials in (ε, x). Lemma F's structural zeros are dropped after a check.
  - **One set of formulas, two arithmetics.** G₁, W₂, ĝ, q and the derivative bounds of pass 1 are written once. A point
    arithmetic (acb jets of f, x f′, (x d/dx)²f) checks Lemma R and is the planted truth. A cell arithmetic gives norm
    bounds uniform in n ≥ n₀: radial cells for N0, N1 and the ray R (a cell [0, 10⁻⁶] with powers of r kept, 24
    log-spaced cells to 0.05, 160 to 20 with breaks at 1 ∓ δ/2, 1 ∓ 0.01 and 1), and F as one region in (ρ, X). Each
    bound is affine in h (a product of two remainders folded with h ≤ H_max), so P is built once per n₀.
  - **Gains.** Lemma K.1–K.3 evaluated per target cell (the arc term α e^{H α} where N_r is not bounded below), and
    K.3's γ_F on F.
  - **Closure.** Iterate h ← P(h) from 0 to its fixed point h*; then test P(h) < h strictly in balls at h = h* + t u,
    (I − J)u = h*, J the Jacobian of P at h*, for t = 10⁻⁴ … 0.3, with h ≤ H_max. Not the certificate's descent.
- **Pass criteria.**
  - **(P1) Structure.** Lemma F's dropped coefficients contain 0 over the box and are below 10⁻⁶⁰ at the centre. §3's
    atom table is compared, not required.
  - **(P2) Identities.** I1–I4, xV^K′ = ΩS^K and my factorizations of Λ, (A^K)⁻¹ and q, at 6 random complex points
    (x, n) at the box centre: relative residual below 10⁻⁴⁰.
  - **(P3) Planted instances.** On 11 cells at ln n₀ = 73.89, with h = (2.4×10⁶, 6.3×10⁶, 6.2×10⁵, 1.7×10⁵), random
    remainders of norm exactly h·w at sampled points, their derivatives from pass 1's equations: every exact quantity
    below its bound (ratio < 1).
  - **(P4) Kernel and gains.** Lemma K.1's margin on the domain's ray on a grid t ∈ [10⁻⁴, 10⁶]. The scalar kernel
    e^{(n−1)(Φ(x)−Φ(s))} (H′ = 0) integrated along P_x at n = 300 for 6 targets, below the gain formula.
  - **(P5) Closure search, planted.** An affine map whose spectral radius crosses 1 at L = 58.946: not closed at
    L − 0.2, closed at L + 0.2.
  - **(P6) The claim.** Strict closure on 𝒟_n at ln n₀ = 62 with d₀ = 0, and at 73.89 with d₀ = 10⁷. Then the
    smallest closing ln n₀ by bisection to 0.25, for d₀ = 0 and d₀ = 10⁷, on 𝒟_n and on 𝒟′_n. If either point of the
    claim does not close here, that is reported as not confirmed by this implementation, and located after the
    comparison; no setting is changed to make it close.
  - **(P7) Comparison,** after the commit of (P6): h, s_*, K_F, γ_F at 73.89 and 62 against §§5, 7.1. A ratio outside
    [1/3, 3] is investigated.
- **Controls.**
  - **(K1) Scaled atom.** S₂'s top coefficient × 1.001: (P1) must fail.
  - **(K2) Dropped term.** ρ₂ without its first term: I1 must fail. x W₂ dropped from the formulas: I2 must fail. In the
    cell arithmetic only, ρ₂ dropped from N₁, or W₂ dropped: (P3) must fail.
  - **(K3) Wrong κ.** The decay margin taken as sin 0.4 with the domain at κ = 0.3: the kernel check must fail. κ = 0.02
    throughout (consistent but too small): no closure at 73.89 (s_* < 0).
  - **(K4) Sensitivity,** reported, no pass bar: τ_D × 10.
  - **Found insensitive during development**, recorded here: dropping half of the product rule in every derivative
    (P3 still passes; the dropped half is small against the bounds' slack), and the gain check under the wrong κ margin
    (the gain bounds are about 8 times the planted integrals at n = 300).
- **Output.** Logs and JSON records go to the raw-data repository as `I1061-mac/`. The code and this section stay in the
  branch.

### 7.2 Results (own numbers, committed before the comparison)

Logs and JSON records are in the raw-data repository, `I1061-mac/` (`run_i1061.sh`, `run_i1061b.sh`,
`run_i1061c.sh`), run 2026-11-21 02:37–04:33 UTC with the code at 302a7197. Each n₀ takes one to four builds of
379 cells at 33–41 s each.

**The claim is confirmed: P(h) < h closes at ln n₀ = 62 with d₀ = 0, and at ln n₀ = 73.89 with d₀ = 10⁷, on 𝒟_n.**
Every component of P(h) is below h as balls (upper end of P(h) below the lower end of h), with h ≤ H_max.

| ln n₀ | d₀ | closes | h = (h_V, h_S, h_β, h_c) | ρ(J) at h* | s_* | K_F | γ_F |
|---|---|---|---|---|---|---|---|
| 62 | 0 | yes | (6.58e6, 1.77e7, 1.06e6, 3.21e5) | 0.880 | 0.1636 | 2.033 | 0.5479 |
| 73.89 | 0 | yes | (1.62e6, 4.37e6, 4.38e5, 1.12e5) | 0.647 | 0.1875 | 1.763 | 0.4151 |
| 73.89 | 10⁷ | yes | (1.02e8, 1.38e8, 1.18e7, 1.27e7) | 0.686 | 0.1875 | 1.763 | 0.4151 |
| 62 | 10⁷ | no: no fixed point below 10¹¹ | | | | | |

In every closing run both maxima, of P_S and of P_β, are attained on F. Doubling the cells (n0c = 48, n1c = 320)
changes no printed digit of h at 62 (d₀ = 0) or at 73.89 (d₀ = 10⁷) (`fine_*.log`).

**Smallest closing ln n₀** (bisection; "not at" is the largest tested ln n₀ that did not close):

| d₀ | domain | closes at | not at | ρ_max at the two ends | how it fails below |
|---|---|---|---|---|---|
| 0 | 𝒟_n | 59.9375 | 59.75 | 0.010478, 0.010511 | ρ(J) → 1 (0.961 at 59.9375) |
| 10⁷ | 𝒟_n | 70.4375 | 70.25 | 0.008916, 0.008940 | no self-consistent H_max; ρ(J) = 0.763 at 70.4375 |
| 0 | 𝒟′_n | ≤ 11 (the bracket's end) | | 0.00927 at 11 | |
| 10⁷ | 𝒟′_n | 12.4062 | 12.0546 | 0.008877 at 12.4062 | no self-consistent H_max; ρ(J) = 0.754 at 12.4062 |

- On 𝒟_n the ln n₀ dependence enters through ρ_max(n₀) = (1 + R′_{n₀})²/n₀ alone. The N0 and N1 cells contribute
  terms of relative size ε₀ ≤ e^{−54}, and F depends on n₀ only through ρ_max and n₀/(n₀ − 1).
- **On 𝒟′_n (|x|² ≤ Z_B n, Z_B = 0.0085) neither 62 nor 73.89 is a threshold of the bootstrap.** There
  ρ_max = (1 + (Z_B n₀)^{1/2})²/n₀ stays near 0.0085, and the closure gives the same h at ln n₀ = 54, 62 and 73.89,
  with and without the offset. A second pair of bisections (`run_i1061c.sh`) went down to ln n₀ = 11, below which F
  is empty ((Z_B n)^{1/2} < x_F for ln n < 10.8). Without the offset the closure holds at 11, with h = (2.59e6, 6.98e6,
  5.61e5, 1.53e5). With d₀ = 10⁷ it holds down to 12.4062, where ρ_max has risen to 0.008877.
- **So the closure is a function of ρ_max alone**, to the resolution of these bisections. Without the offset it
  holds at ρ_max = 0.010478 and fails at 0.010511 (𝒟_n). With d₀ = 10⁷ it holds at 0.008916 (𝒟_n) and 0.008877
  (𝒟′_n), and fails at 0.008940 (𝒟_n) and 0.008951 (𝒟′_n, ln n₀ = 12.0546).
- **The offset threshold 73.89 is not sharp.** With d₀ = 10⁷ the closure holds on 𝒟_n down to ln n₀ = 70.4375. The
  certificate ran the offset only at 73.89 (B5(1)'s threshold), so this is consistent with the claim.

**Checks** (§7.1's criteria):

| check | bar | result |
|---|---|---|
| (P1) structural zeros, centre / box | below 10⁻⁶⁰ / contain 0 | largest 1.14×10⁻⁶⁹ (τ_v) / all contain 0: PASS |
| (P1) §3's atom table | compared | reproduced to its digits: V 5.084, 48.3, 526, 6.0e3; S 15.9, 254, 4.0e3, 5.8e4; β 12.9, 254, 3.3e3, 4.9e4; c − 1 12.9, 177, 2.1e3, 2.5e4; Γ 9.69, 191, 2.8e3, 3.8e4; τ_D, τ_b 9.3e5, 7.9e5; τ_v, ρ₄ 1.3e6, 9.3e5 |
| (P2) Lemma R and factorizations | below 10⁻⁴⁰ | largest 9.6×10⁻⁶⁴ (I3): PASS |
| (P3) planted instances, 11 cells | below 1 | largest just below 1, the R_c integrand on the cell [0, 10⁻⁶]: PASS |
| (P4) Lemma K.1's margin on the ray | ≤ 0 | −9.1×10⁻¹³ (the margin is tight as t → ∞): PASS |
| (P4) scalar kernel integral / gain, n = 300 | below 1 | largest 0.106: PASS |
| (P5) planted closure search, threshold 58.946 | open at −0.2, closed at +0.2 | as required: PASS |

The (P3) ratio is tight by construction: the R_c integrand is dominated by |[c^K R̂_β]| ≈ |R̂_β|, and the instance
takes |R̂_β| = h_β w exactly.

**Controls:**

| control | required | result |
|---|---|---|
| K1: S₂'s top coefficient × 1.001 | (P1) fails | τ_D's dropped coefficients no longer contain 0 (0.232 at the centre): exit 1 |
| K2: ρ₂ without its first term | I1 fails | I1 relative residual 0.51: exit 1 |
| K2: x W₂ dropped from the formulas | I2 fails | I2 residual 19.9: exit 1 |
| K2: ρ₂ dropped in the cell arithmetic only | (P3) fails | exact/bound up to 1.2×10²⁹: exit 1 |
| K2: W₂ dropped in the cell arithmetic only | (P3) fails | exact/bound up to 398: exit 1 |
| K3: decay margin sin 0.4, domain κ = 0.3 | kernel check fails | margin +0.094: exit 1 |
| K3: κ = 0.02 throughout | no closure at 73.89 | s_* = −0.083: not closed, exit 2 |
| K4: τ_D × 10 at 62 (no bar) | reported | still closes, h = (5.03e7, 1.36e8, 6.11e6, 2.03e6), ρ(J) = 0.916 |

K4 shows that the forcing's size moves h, not the closure. ρ(J) depends on the forcing only through the folded
quadratic terms. So a wrong atom is caught by (P1), not by the closure. The two insensitive checks recorded in the
protocol behave as recorded: half of the product rule dropped leaves (P3) at its value, and the gain check under the
wrong margin gives 0.119.

**The search driver was changed once, after the first bisection** (069f22c0; the first driver's logs are in
`I1061-mac/first_driver/`). The first bisection gave 60.125. At 59.9375 its fixed point lay just under H_max, so the
test point h* + t u left the range where the bounds hold and was rejected. The driver now rebuilds the bounds until
h* ≤ H_max ≤ 1.2 h*, and tests only points with h ≤ H_max. It also has a polyhedral fallback: P is a maximum of
affine maps, so {h : P(h) < h} is a linear feasibility problem. No run above needed the fallback. The bounds, the
cells and the pass criteria did not change. Every certificate point is verified in balls whichever way it was found.

### 7.3 The comparison with the certificate

Opened after 700cd8c9: `b8m_bounds.py`, `b8_alg.py`, `b8m_scan.py`, the scan logs `b8m_scan_K4_box.log`,
`b8m_scan_K4_d0_1e7.log`, `b8m_scan_K4_d0.log`, `b8m_scan_K4_fixedZ.log` and `b8m_atoms_K4.log`.

**Fixed points of P** (the certificate's `b_fixed` and mine), and the certified h (the certificate's `hyp`):

| ln n₀ | d₀ | | V | S | β | c |
|---|---|---|---|---|---|---|
| 62 | 0 | fixed point, here / certificate | 1.016 | 1.016 | 1.056 | 0.986 |
| 62 | 0 | certified h, certificate / here | 7.16e6 / 6.58e6 | 1.91e7 / 1.77e7 | 1.09e6 / 1.06e6 | 3.57e5 / 3.21e5 |
| 73.89 | 0 | fixed point, here / certificate | 0.747 | 0.747 | 0.717 | 0.739 |
| 73.89 | 0 | certified h, certificate / here | 2.41e6 / 1.62e6 | 6.27e6 / 4.37e6 | 6.17e5 / 4.38e5 | 1.67e5 / 1.12e5 |
| 73.89 | 10⁷ | fixed point, here / certificate | 1.110 | 1.246 | 1.112 | 1.019 |
| 73.89 | 10⁷ | certified h, certificate / here | 9.71e7 / 1.02e8 | 1.20e8 / 1.38e8 | 1.13e7 / 1.18e7 | 1.28e7 / 1.27e7 |

Every ratio lies in [0.72, 1.25], inside (P7)'s [1/3, 3]. The kernel constants agree to 3–4 digits:

| ln n₀ | | s_* | H_F | N_F | K_F | γ_F |
|---|---|---|---|---|---|---|
| 62 | certificate | 0.16364 | 14.390 | 98.57 | 2.0327 | 0.54769 |
| 62 | here | 0.16360 | 14.393 | 98.57 | 2.0334 | 0.54790 |
| 73.89 | certificate | 0.18751 | 14.044 | 117.48 | 1.7630 | 0.41504 |
| 73.89 | here | 0.18749 | 14.047 | 117.48 | 1.7634 | 0.41514 |

Mine is larger by 2×10⁻⁴ in H_F because my F majorant bounds |x|^m by X^m, dropping θ^m. The thresholds agree:
the certificate closes at 62 and fails at 58 ("c lower bound"), and mine closes at 59.9375 and not at 59.75. Its
`fixedZ` run (ρ_max = 0.0085 at ln n₀ = 90) gives the 73.89 values to five digits, which is §7.2's observation that
the closure depends on ρ_max only.

**Where the two differ, located by reading the certificate's code:**
- *One box per region against radial cells.* The certificate bounds N0, N1, R and F each as one box. On N1 that box
  takes X²/|x² − 1| ≤ 230 (`ell["N1"]`) and on R ≤ 2√2. Its β forcing on N1 is then 5.1×10⁵ (`gl_N1`) and pins P_β at
  6.10×10⁵ for ln n₀ = 73.89, 70 and 66 (B8_constants.md §7.2). On my cells N1's β forcing is below F's, and both
  maxima sit on F. This is the 25–30 % at 73.89. At 62 F dominates in both, and the fixed points agree to 6 %.
- *Products of norms against exact cancellations.* The certificate bounds Λ G₁ as ‖(D^K)⁻¹‖‖A^K‖‖(A^K)⁻¹‖|N₁|,
  q(ΛG₁ + xW₂) as ‖q‖ times that, ρ₂ and ρ₃ term by term, and keeps (n − 1)δD S and δD D⁻¹ A₀ S apart. I use
  Λ G₁ = (D^K)⁻¹N₁, q(ΛG₁ + xW₂) = ℓ̂(I + e)⁻¹[N₁ + (I − δD D⁻¹)N₂]/(n − 1), ρ₂ det C and ρ₃ det C² as exact
  polynomials, and −(n − 1)x²δD D⁻¹S. These matter on N0 and near the light cone, not on F.
- *The weight w₁ on F.* My cells carry w = θρ^{K+1} exactly and bound w₁ = w/θ by w/θ_F, a factor 21/20 on the R_V
  and R_c terms. The certificate keeps θ in its monomials. With the offset, h_V and h_c are large and this factor
  shows. A diagnostic run with w₁ ≤ w on F (unsound, `diag_thF.py`) gives h* = (9.76e7, 1.26e8, 1.09e7, 1.25e7). That
  is about 40 % of the gap in h_S; the rest was not traced.
- *The far sup.* The certificate takes, per monomial, the smaller of X_lo^a n₀^e and X_lo^{a+2e}ρ_max^{−e}, using
  n ≥ n₀ at small X. Mine uses the (X, ρ) box only.
- *The closure test.* The certificate descends from 1.1 times its fixed point by h ← 1.01 P(h). Mine tests
  h* + t u with (I − J)u = h*, with H_max self-consistent.

**What is shared.** The statements listed in §7.1, the settings, the box centre and ω∞, d₀ and Z_B, and the ball
library (python-flint 0.9.0 on FLINT 3.6.0). No code is shared: the series, the atoms, the bound arithmetic, the
gains, the identities' check and the closure search are this review's own.

### 7.4 Discrepancies and observations (reported, not fixed)

1. **The threshold 62 belongs to 𝒟_n, not to 𝒟′_n.** Item 4's row in §1 and issue #1061 state the closure "on
   𝒟′_n, closing for ln n₀ ≥ 62". On 𝒟′_n (fixed Z_B = 0.0085) the bootstrap closes far lower: at ln n₀ = 11 here
   without the offset, and from 12.41 with d₀ = 10⁷. The value 62 is the threshold on 𝒟_n, whose radius
   (κ₁n/(cos κ ln n))^{1/2} gives ρ_max ≈ κ₁/(cos κ ln n₀) > Z_B for ln n₀ < 73.89. The certificate's own `fixedZ` run
   shows the same. C_selection.md §13.1's row (n ≥ e^{62}; with the offset, n ≥ e^{73.89}) is correct but
   conservative. No proved statement changes.
2. **The offset threshold 73.89 is not sharp.** With d₀ = 10⁷ the closure holds on 𝒟_n down to ln n₀ = 70.4375
   here. The certificate ran the offset only at 73.89, which is all B5(1) needs.
3. **§3's atom table omits V's ε⁴ entry** (7.04×10⁴). The certificate's atoms carry it (its x V′ at ε⁴ is
   1.727×10⁵, as mine); `b8m_atoms_K4.log` prints four entries per row, and the table copied them.
4. **B8_constants.md §7.2's "P_β is almost all forcing on N1"** describes the certificate's N1 box, not the
   problem. On finer cells the N1 forcing falls below F's.
5. **The scaled-atom control works through the structure check only.** τ_D × 10 still closes at 62 (§7.2, K4). A
   check that a wrong atom moves the closure would not fire; Lemma F's structural zeros do.

### 7.5 Reproduce

From `solver/proof/review_p2c/`, with the raw-data repository cloned beside this checkout:

```
RAW=../../../../choptuik-large-d-raw/I1061-mac
python3 p2c_b8_series.py --centre                      # (P1), STRUCTURE PASS, exit 0
python3 p2c_b8_series.py --centre --mutate=atom        # K1, STRUCTURE FAIL, exit 1
python3 p2c_b8_boot.py --check=identities              # (P2), largest residual 9.6e-64, exit 0
python3 p2c_b8_boot.py --check=identities --mutate=drop_rho2   # K2, I1 0.51, exit 1
python3 p2c_b8_boot.py --check=instances --L0=73.89    # (P3), exit 0 (about 4 s)
python3 p2c_b8_boot.py --check=instances --L0=73.89 --mutate=bound_W2   # K2, 398, exit 1
python3 p2c_b8_boot.py --check=kernel --mutate=kappa   # K3, margin +0.094, exit 1
python3 p2c_b8_boot.py --L0=62                         # closes, h = (6.58e6, 1.77e7, 1.06e6, 3.21e5) (about 80 s)
python3 p2c_b8_boot.py --L0=73.89 --d0=1e7             # closes, h = (1.02e8, 1.38e8, 1.18e7, 1.27e7)
python3 p2c_b8_boot.py --bisect=56,62                  # closes at 59.9375, not at 59.75 (about 25 min)
RAW=$RAW bash $RAW/run_i1061.sh; RAW=$RAW bash $RAW/run_i1061b.sh; RAW=$RAW bash $RAW/run_i1061c.sh   # everything
```

`run_i1061.sh` was stopped after its `run_L62_d1e7` step; `run_i1061b.sh` runs the steps after it, with the offset
brackets corrected. Times are on an M-series Mac at nice 10.

**Not done.** This review's code has not itself been reviewed. (H8)'s conversion was item 3 (§5) and is not redone.
The bootstrap was run only for M = 1, K = 4, κ = 0.3, κ₁ = 0.6, δ = 0.05 and x_F = 20.

## 8. Lemma B3.7's Gevrey certificate, checked independently

Issue #354, part 1. **Claim under review** ([proof/B3_borel.md](../proof/B3_borel.md) §2.7 and §6): for M = 1,
F = 2.72 sin θ and ω = 2π/1.64389375, the vector V of `b3_gevrey_certificate.py` satisfies Φ(t₁, V) ≤ V at
t₁ = 0.015363 (centre gauge, ρ = 0.75), 0.008119 (centre, ρ = 1.05) and 0.006066 (light cone, ρ = 1.05). Φ majorizes
the normalized norms of the outer recursion, so ‖D_k‖ ≤ V_m k! t₁⁻ᵏ and ‖S_k‖ ≤ V_s k! t₁⁻ᵏ for every k. Written
2026-12-17 by Claude (Anthropic) under Nathan Moinvaziri's direction, by a fresh agent that had not worked on B3 or
read its derivation sessions. Not reviewed.

### 8.1 Protocol, fixed before the run

- **Independence.**
  - **Read:** B3_borel.md §2.7 and §6, the docstring of `b3_outer_m1.py` (its four equations and the two gauges), the
    four logs `b3_gevrey_certificate_{rho0.75,rho1.05,lc_rho1.05,mutate_m0}.log`, AGENTS.md and issue #354.
  - **Run before the comparison:** `b3_outer_m1.py 3 --gauge=centre --xs=0.5`, to read its JSON layout. Its S₁(0.5)
    has real part 0.68 × 3.8222, so its `--w` is ω/ω∞ with ω∞ = 2π/1.64389375, and D₁'s x³ coefficient
    15.594 + 27.210i is A/2 (3ω + i(ω² + A² − 2)), as derived by hand from the equations below.
  - **Not opened** until this review's Φ′ and recursion are committed: the body of `b3_gevrey_certificate.py` and
    `b3_outer_m1.py` past its docstring.
- **Method, own** (`solver/proof/review_354/`; mpmath 1.3.0, Python fractions).
  - **Φ′** (`phi_prime.py`), derived below, as named terms whose sum is each row. The same code runs on exact
    `Fraction`s (the certificate check) and on truncated power series in t with mpmath coefficients (the term audit).
    A = 2.72, ρ and γ are exact decimals; ω is rounded up from a 41-digit upper bound of π. Every coefficient of Φ′ is
    nonnegative, so these inputs give an upper bound of Φ′.
  - **Recursion** (`outer_rec.py`): the four equations solved order by order in mpmath at 320 bits, the x-coefficients
    of D_k, S_k (harmonic +1), G_k, B_k (harmonic 0) kept exactly as polynomials, each new coefficient built as the sum
    of the named pieces of the table below.
  - **Own t₁:** the fixed point V*(t) of V = Φ′(t, V) by iteration from 0 and Newton; the Perron vector w of
    ∂Φ′/∂V at V*; candidates V = V* + δw rounded to rationals, checked exactly. Bisection on t.
- **Pass criteria** (`review.py`, exit 1 if any fails).
  - **(C1)** Φ′(t₁, V) ≤ V in exact rationals, at the certificate's t₁ and V as printed in its logs (7 digits), for
    the three configurations.
  - **(C2)** My largest certified t₁ and its V, reported with no bar, and checked as in (C1).
  - **(C3) Term audit.** For k ≤ 40, the norm of every piece of the recursion, divided by k! (by (k−1)! for β and μ),
    is at most the coefficient of tᵏ of its Φ′ term evaluated on the series of actual normalized norms (ratio
    ≤ 1 + 10⁻⁶⁰). This checks each term against the size of what it bounds; a dropped or too small term fails it.
  - **(C4) Agreement** with `b3_outer_m1.py`, run as a program with K = 40 and the same gauge: D_k, S_k, G_k and
    B_{k+1} at x = 0.3, 0.75 and 1.05, the x³, x⁵, x⁷ coefficients of D_k, the x⁰, x², x⁴ coefficients of G_k, and
    G_k(0), G_k(1). Bar: relative difference ≤ 10⁻³⁰.
  - **(C5)** ‖D_k‖ ≤ k! V_m t₁⁻ᵏ and ‖S_k‖ ≤ k! V_s t₁⁻ᵏ for k ≤ 40, with the certificate's (t₁, V) and with mine.
  - **(C6)**, after the comparison: each term of the certificate's Φ equals or dominates its term in Φ′. Every
    mismatch is reported, not fixed.
- **Controls**, each must fail with exit 1 and stays runnable:
  - **(K1)** `--mutate=m0`: ‖D₀‖/10 in Φ′. (C3) must fail at k = 0, and (C5) must fail with my own t₁ and V.
  - **(K2)** `--mutate=drop_mu_m`: the term ½(1 + t)μm dropped from Φ′. (C3) must fail.
  - **(K3)** `--mutate=sign`: the sign of [UΔ]_k flipped in my D equation. (C4) must fail.
- **Output.** Logs to the raw-data repository as `I354-mac/`. The code and this section stay in the branch.

**The recursion** (from the four equations of `b3_outer_m1.py`'s docstring; order k ≥ 1). Write U = c(b − 1),
CB = cb and Q = SS̄ + ΔΔ̄ (the bar conjugates the coefficients), with c₀ = b₀ = CB₀ = 1, c_i = −G_i, B₁ = 0, S₀ = 0 and
D₀ = −iAx:
- B_{k+1} = [bQ]_{k−1} + (1 − x∂)B_k + [(b − 1)²]_k − [(b − 1)²]_{k+1}, from the b equation at order k + 1;
- x G_k′ = U_k − U_{k+1}, from the c equation at order k + 1, with G_k(0) = 0 (centre) or G_k(1) = 0 (light cone);
- S_k = x²D′_{k−1} + iωxD_{k−1} − x[cS′]_{k−1} − Σ_{i≥1} CB_i S_{k−i} + Σ_{i≥0} CB_i S_{k−1−i};
- D_k = xS_k + (x∂ − 1)⁻¹[iωxS_k − [UΔ]_{k+1} + [UΔ]_k + Σ_{i≥1} G_i (x∂ − 1)D_{k−i}], using
  (x∂ − 1)⁻¹x²S′ = xS. Every piece in the bracket is O(x³) and odd, so (x∂ − 1)⁻¹ costs at most ½ on it.

**The majorant Φ′.** Norms ‖f‖ = Σ|f_j|ρʲ of the harmonic +1 coefficient (D, S) or the harmonic 0 one (G, B, U, CB,
Q), so m₀ = ‖D₀‖ = Aρ. Degrees: D_k 2k + 1, S_k and G_k 2k, B_k 2k − 2. Normalized x̂_k = x_k/k! for m, s, g, κ, q,
and β̃_k = β_{k+1}/k!, μ̃_k = μ_{k+1}/k!. The factorial facts used are i!(k − i)! ≤ k! and
(k − i)·i!(k − i)! ≤ k! for 1 ≤ i ≤ k − 1.

| row | piece of the recursion | its norm is at most | term of Φ′ |
|---|---|---|---|
| m | D₀ | Aρ | m₀ |
| m | xS_k | ρ s_k | ρ s |
| m | (x∂ − 1)⁻¹ iωxS_k | ½ωρ s_k | ½ωρ s |
| m | (x∂ − 1)⁻¹[UΔ]_{k+1} | ½ Σ μ_i m_{k+1−i} | ½ μm |
| m | (x∂ − 1)⁻¹[UΔ]_k | ½ Σ μ_i m_{k−i} | ½ tμm |
| m | (x∂ − 1)⁻¹ Σ G_i(x∂ − 1)D_{k−i} | Σ (k − i) g_i m_{k−i} | gm |
| s | x²D′_{k−1} | (2k − 1)ρ m_{k−1} | 2ρ tm |
| s | iωxD_{k−1} | ωρ m_{k−1} | ωρ tm |
| s | xS′_{k−1} | 2(k − 1) s_{k−1} | 2ts |
| s | Σ_{i≥1} xG_iS′_{k−1−i} | Σ 2(k − 1 − i) g_i s_{k−1−i} | 2tgs |
| s | Σ_{i≥1} CB_iS_{k−i}, CB − 1 = −G + B − GB | Σ (g_i + β_i + Σ_j g_jβ_{i−j}) s_{k−i} | (g + tβ + tgβ)s |
| s | Σ_{i≥0} CB_iS_{k−1−i} | Σ κ_i s_{k−1−i} | tκs |
| β | Q_{k−1} | q_{k−1} | tq |
| β | Σ_{i≥2} B_iQ_{k−1−i} | Σ β_i q_{k−1−i} | t²βq |
| β | (1 − x∂)B_k | (2k − 3)β_k | 2tβ |
| β | [(b − 1)²]_{k+1} | Σ β_iβ_{k+1−i} | tβ² |
| β | [(b − 1)²]_k | Σ β_iβ_{k−i} | t²β² |
| μ | B_{k+1} | β_{k+1} | β |
| μ | Σ_{i≥1} G_iB_{k+1−i} | Σ g_iβ_{k+1−i} | gβ |
| g | ∫U_{k+1}/x, with its gauge constant | γ μ_{k+1} | γμ |
| g | ∫U_k/x, with its gauge constant | γ μ_k | γtμ |
| κ | CB_k = δ_{k0} − G_k + B_k − Σ G_iB_{k−i} | δ_{k0} + g_k + β_k + Σ g_iβ_{k−i} | 1 + g + tβ + tgβ |
| q | Σ S_iS̄_{k−i} | Σ s_is_{k−i} | s² |
| q | Σ D_iD̄_{k−i} | Σ m_im_{k−i} | m² |

γ = ½ in the centre gauge (∫ f/x costs ½ on O(x²)). In the light-cone gauge the constant −h(1) has |h(1)| ≤ ‖h‖ for
ρ ≥ 1, so γ = 1. So Φ′ is B3_borel.md §2.7's Φ with two differences: the s row uses the variable κ where §2.7
writes (1 + g)(1 + tβ) (equal at the fixed point, and V_κ ≥ Φ′_κ(V) in the check), and the β row has 2tβ where §2.7
has 3tβ: on B_k's powers x² … x^{2k−2}, |1 − j| ≤ 2k − 3 and (2k − 3)/k < 2. At one order the dependence is acyclic,
β̃ → μ̃ → g → κ → s → m → q, as in §2.7.

### 8.2 Results (own numbers, committed before the comparison)

Logs and JSON records are in the raw-data repository, `I354-mac/` (ba9d255a, `run_i354.sh`), run 2026-12-17
07:53–07:56 UTC with the code at c62393ee. One configuration takes about 12 s, the search for my own t₁ included.

**The claim is confirmed with this review's majorant: Φ′(t₁, V) ≤ V holds in exact rationals at the certificate's t₁
and V in all three configurations, and every term of Φ′ passes the audit.** So ‖D_k‖ ≤ V_m k! t₁⁻ᵏ and
‖S_k‖ ≤ V_s k! t₁⁻ᵏ hold with the certificate's constants by a majorant derived and coded here.

| configuration | certificate's t₁ | largest Φ′/V there (row) | my V*_m at that t₁ | my t₀ (float) | my largest certified t₁ | my V_m, V_s there |
|---|---|---|---|---|---|---|
| centre, ρ = 0.75 | 0.015363 | 0.99917 (g) | 3.0696 | 0.0159892 | 0.015989216 | 3.490, 0.2946 |
| centre, ρ = 1.05 | 0.008119 | 0.99956 (g) | 4.3447 | 0.0084122 | 0.0084121776 | 4.901, 0.2954 |
| light cone, ρ = 1.05 | 0.006066 | 0.99969 (g) | 4.1384 | 0.0062800 | 0.0062800453 | 4.613, 0.2163 |

- V*_m is the minimal fixed point of Φ′ at the certificate's t₁. It is 4 % below the certificate's V_m (3.196, 4.496,
  4.269), as expected of a smaller system.
- My t₀ is above the certificate's printed t₀ (0.015838, 0.008370, 0.006253) by 0.95 %, 0.50 % and 0.43 %. My
  largest certified t₁ is within 10⁻⁶ of my t₀, and 4.1 %, 3.6 % and 3.5 % above the certificate's t₁, which sits at
  0.97 of its t₀. The spectral radius of ∂Φ′/∂V there is 0.9997.

**Checks** (§8.1's criteria):

| check | bar | result |
|---|---|---|
| (C1) Φ′(t₁, V) ≤ V at the certificate's numbers | exact | holds in all three; largest ratio 0.99917, 0.99956, 0.99969, all in the g row: PASS |
| (C3) term audit, k ≤ 40 | ratio ≤ 1 | largest 1, attained where the bound is an equality: ‖xS_k‖ = ρ‖S_k‖, B_{k+1} in μ and G_k in κ at every k, and sums with one term at k ≤ 1 (D₀, [UΔ]₂, iωxS₁, U₂ in G₁, Q₀, CB₀). Every other term stays at or below 0.78: PASS in all three |
| (C4) agreement with `b3_outer_m1.py` | 10⁻³⁰ relative | 760 numbers per configuration; largest relative difference 4.4×10⁻⁶⁰, the 60 digits its JSON prints. The 40 values zero by the gauge (G_k(0) in the centre gauge, G_k(1) in the light cone) differ by at most 2.4×10⁻⁹⁷ of the size of their terms: PASS |
| (C5) with the certificate's (t₁, V) | ≤ 1 | ‖S_k‖/bound at most 0.3679, 0.3766, 0.3839, all at k = 1. ‖D_k‖/bound at most 0.064, 0.066, 0.052 for k ≥ 1, and 0.638, 0.635, 0.669 at k = 0 (‖D₀‖ = Aρ against V_m): PASS |
| (C5) with my (t₁, V) | ≤ 1 | S at most 0.328, 0.337, 0.344 (k = 1); D₀ 0.585, 0.583, 0.619: PASS |
| structure | parity and degree of D_k, S_k, G_k, B_k | no violation |

The parity of each series and the degrees 2k + 1, 2k, 2k, 2k − 2 used in the derivation hold exactly through k = 40.

**Controls:**

| control | required | result |
|---|---|---|
| K1: ‖D₀‖/10 in Φ′ | (C3) and (C5) with my t₁ fail | (C3) ratio 10 at k = 0. My t₁ becomes 0.0582, 0.0329, 0.0309, and (C5) gives S₁ at 1.19, 1.26, 1.44 of its bound and D₀ at 2.24, 2.16, 2.50: exit 1 |
| K2: ½(1 + t)μm dropped | (C3) fails | [UΔ]₂ has no term: ratio ∞ at k = 1: exit 1 |
| K3: sign of [UΔ]_k flipped | (C4) fails | relative difference 1.98 (G₁₁(0.75), both centre configurations) and 1.96 (B₁₂(1.05), light cone): exit 1 |

Under K2 the bound check (C5) still passes: my t₁ grows to 0.0206, 0.0110 and 0.0076, and S₁ reaches only 0.29–0.32
of its bound. So the comparison with the actual ‖D_k‖, ‖S_k‖ alone does not catch a dropped term. The term audit does.

**The comparison metric was changed once, after the first run** (c62393ee; the first run's logs are in
`I354-mac/first_run/`, code at 66c23bf7). The first run failed (C4) on the light cone only, at G₂(1): b3_outer_m1
prints 0 and mine was 10⁻⁹⁴, a relative difference of 1. G_k(1) = 0 is the light-cone gauge condition. Values zero by
construction (at most 10⁻⁵⁰ of the size of their terms) are now measured against the size of their terms,
Σ|p_j||x|ʲ. All other numbers keep the relative bar, and the first run's other results are unchanged.

### 8.3 The comparison with the certificate

Opened after 357be28d: `b3_gevrey_certificate.py` (142 lines). The body of `b3_outer_m1.py` was not read at all; (C4)
runs it as a program and reads its JSON. `compare.py` (7729bddc; the t₀ line added in 5a3dd419) transcribes the
certificate's Φ (its lines 46–56) and its float bisection, for the comparison only. Its logs and the certificate's
reruns are in `I354-mac/` (2bcf5c0c).

**The certificate's own commands**, from `solver/proof` at nice 10, take 0.6 s each. Their output is identical to the
four committed logs, and they exit 0, 0, 0, and 1 under `--mutate=m0` (`cert_*.log`).

**Term by term** (compare.py's (T2), in exact rationals at the certificate's printed (t₁, V); the last column at
centre ρ = 0.75):

| row | Φ (certificate) | Φ′ (this review) | relation | Φ / Φ′ |
|---|---|---|---|---|
| m | m₀ | m₀ | equal | 1 |
| m | ρ(1 + ω/2)s | ρs + ½ωρs | equal | 1 |
| m | (1 + t)μm/2 | ½μm + ½tμm | equal | 1 |
| m | gm | gm | equal | 1 |
| s | (2ρ + ωρ)tm | 2ρtm + ωρtm | equal | 1 |
| s | 2t(1 + g)s | 2ts + 2tgs | equal | 1 |
| s | (g + tβ + tgβ)s | (g + tβ + tgβ)s | equal | 1 |
| s | t(1 + g)(1 + tβ)s | tκs | Φ substitutes the κ row | 0.99867 (0.99866 at centre 1.05, 0.99823 at light cone) |
| β | t(1 + tβ)q | tq + t²βq | equal | 1 |
| β | 2tβ + tβ | 2tβ | Φ larger | 1.5 |
| β | tβ² | tβ² | equal | 1 |
| β | t²β² | t²β² | equal | 1 |
| μ | (1 + g)β | β + gβ | equal | 1 |
| g | (1 + t)μ·GF, GF = ½ or 1 | γμ + γtμ | equal | 1 |
| κ | (1 + g)(1 + tβ) | 1 + g + tβ + tgβ | equal | 1 |
| q | s² + m² | s² + m² | equal | 1 |

- *The β row.* The certificate bounds B_k and xB_k′ apart, 1/k ≤ 1 and (2k − 2)/k ≤ 2, which gives 3tβ. Φ′ bounds
  (1 − x∂)B_k at once by (2k − 3)/k < 2. Both are valid. The extra tβ is the whole difference between the two t₀: mine
  are 0.95 %, 0.50 % and 0.43 % higher, and Φ′ with 3tβ in its place has t₀ = 0.01583796, 0.00836965 and 0.00625349,
  within 10⁻⁵ relative of the certificate's t_max (0.01583786, 0.00836959, 0.00625345).
- *The s row's last term.* Both bound Σ_{i≥0} CB_iS_{k−1−i}. Φ′ uses the variable κ. Φ uses κ's row
  (1 + g)(1 + tβ) in its place, the bound that both systems share exactly. The two forms have the same minimal
  solution. At a point where V_κ lies above its row, as the certificate's V does (1.0978 against 1.0963), Φ's term is
  0.13–0.18 % below Φ′'s. So it does not dominate Φ′'s term pointwise; it equals Φ′'s term with Φ′'s κ row
  substituted. (T3) audits Φ's term itself against the actual norms, and it passes.
- *(T3)* The audit of §8.2 with the certificate's terms passes in all three configurations, largest ratio 1 at the
  same equalities.

**The certificate's t₁ and V, replicated (T1).** The transcribed bisection gives t_max to all six printed digits.
t₁ = 0.97 t_max is the rational 5236298/340844313 = 0.01536272662 (centre, ρ = 0.75), 0.008118506146 (centre,
ρ = 1.05) and 0.006065843154 (light cone). The V built as the certificate builds it, with exact rationals for its arb
steps, matches the printed V in all seven digits. Φ at that point matches the printed upper values to 4.4×10⁻⁷, the
printing. Φ(t₁, V) ≤ V holds in exact rationals both at the replicated (t₁, V) and at the printed one.

**The printed 2Φ intervals (T4).** The certificate finds where |2Φ(x)| < t₁ near 1/√2 by float steps of 10⁻⁵ and
prints the ends rounded to nearest. In mpmath intervals, |2Φ(x)| = |ln(x²/(1 − x²))| < t₁ holds exactly on
(0.7043858, 0.7098173), (0.7056702, 0.7085405) and (0.7060337, 0.7081783). Rounded inward these are [0.70439, 0.70981],
[0.70568, 0.70854] and [0.70604, 0.70817]. The printed upper ends 0.70982 (centre, ρ = 0.75) and 0.70818 (light cone)
lie outside: |2Φ(0.70982)| = 0.015378 > t₁ = 0.0153627 and |2Φ(0.70818)| = 0.0060757 > 0.0060658. So compare.py exits 1.
Its control, both ends moved out by 10⁻⁴ on the centre ρ = 1.05 row where (T4) passes, fails as it must.

**What is shared.**
- *Statements.* B3_borel.md §2.7: the norm rules, the normalization by k!, and the step from Φ(t₁, V) ≤ V to the
  bound. The four equations, the gauges and D₀ of `b3_outer_m1.py`'s docstring. I read §2.7's displayed system before
  deriving Φ′. The derivation was done from the equations and departs from the display in two places (2tβ, tκs), but it
  was not blind to its target.
- *Settings.* A = 2.72, ω∞ = 2π/1.64389375 with w = 1, ρ = 0.75 and 1.05, γ = ½ and 1, K = 40, and the margin 0.97
  (in compare.py's replication only).
- *Inputs.* The certificate's printed t₁ and V, for (C1). `b3_outer_m1.py` is both the certificate's source of the
  actual norms and the program my recursion is compared with in (C4); its code was not read.
- *Software.* Python 3.14.7. This review uses `fractions.Fraction` for Φ′ and every certificate check, and mpmath 1.3.0
  for the recursion, the audit and the search for t₁. The certificate uses python-flint 0.9.0 (arb), and
  `b3_outer_m1.py` acb. No code is shared, apart from compare.py's transcription of the certificate's Φ and bisection,
  which serves the comparison only.

### 8.4 Discrepancies and observations (reported, not fixed), and the verdict

1. **The s row's last term differs in form** (§8.3): Φ has t(1 + g)(1 + tβ)s where Φ′ has tκs. Φ's term equals Φ′'s
   with Φ′'s κ row substituted, and at the certificate's V it is 0.13–0.18 % smaller. Both are valid, with the same
   minimal solution. So the acceptance item "each term of Φ equals or dominates its term in Φ′" holds for this term
   only after that substitution.
2. **The β row's 3tβ** against Φ′'s 2tβ: valid and looser. It costs the certificate about 1 % of t₀. B3_borel.md
   §2.7 displays 3tβ, as the code has it.
3. **Two printed 2Φ intervals are too wide at their upper end**, by one unit in the fifth decimal: [0.70439, 0.70982]
   (centre, ρ = 0.75) should read [0.70439, 0.70981], and [0.70604, 0.70818] (light cone) should read
   [0.70604, 0.70817]. The certificate computes them in floating point (`math.log`, steps of 10⁻⁵) and rounds the ends
   to nearest, not inward. B3_borel.md §2.7's table quotes the printed intervals, and its §8 calls the interval
   certified. The summary's [0.7044, 0.7098] (B3_borel.md, top) lies inside the exact interval and is correct.
   Fixed after this review: the certificate now rounds both ends inward and checks them in arb (2Φ increases on
   (0, 1), so the ends decide the interval), with a control `--mutate=ends` that moves the upper end out by 10⁻⁴
   and must fail. That also takes the centre ρ = 1.05 interval's upper end from 0.70854 to 0.70853, and §2.7's
   table quotes the new intervals.
4. **The quoted t₁ are rounded to nearest**, so they lie above the certified rationals by 1.8×10⁻⁵, 6.1×10⁻⁵ and
   2.6×10⁻⁵ relative. This is harmless: Φ(t₁, V) ≤ V holds at the printed (t₁, V) with Φ (T1) and with Φ′ (C1).
5. **The "actual / bound" column starts at k = 1.** The certificate's comparison loops over 1 ≤ k ≤ 40, and its maxima
   (0.368, 0.377, 0.384) are S₁'s. At k = 0, ‖D₀‖/V_m is 0.638, 0.635 and 0.669, also below 1. B3_borel.md's column
   says "k ≤ 40".
6. **Cross-references.** The certificate's docstring sends the term-by-term derivation to "B3_borel.md, Section 7";
   it is §2.7. §2.7 says the terms are listed in the certificate's docstring; they are in the code and comments of
   its `Phi`.
7. **The comparison with the actual norms does not catch a dropped term.** With ½(1 + t)μm dropped from Φ′ (K2), (C5)
   still passes: the margin of about 0.37 absorbs it. The certificate's "independent check (can fail)" has the same
   blind spot; the term audit (C3) catches it. B3_borel.md §6 already calls that comparison a consistency check.

**Verdict.** Lemma B3.7's certified constants for M = 1 are confirmed by an independent implementation, in all three
configurations. Every acceptance item passes: Φ′ certifies at the certificate's t₁ and V; every term of Φ equals or
dominates its term in Φ′, the s row's last term after the κ row is substituted (item 1); the second recursion agrees
with `b3_outer_m1.py` to 4.4×10⁻⁶⁰ and stays under k! V t₁⁻ᵏ; and what the two share is listed above. The 2Φ
intervals of B3_borel.md §2.7's table need the correction of item 3.

**Proposed text for other files** (not edited here):
- B3_borel.md §2.7's table: the 2Φ column as in item 3, or computed in intervals and rounded inward by the
  certificate.
- C_selection.md's "Also not done" list (item 1, near line 1048): drop "`b3_gevrey_certificate.py` (B3.7, not on the
  critical path)", or add "(reviewed: notes/P2_remaining.md §8)".

### 8.5 Reproduce

From `solver/proof/review_354/`, with mpmath 1.3.0 and python-flint 0.9.0 (for `b3_outer_m1.py`):

```
python3 review.py                        # (C1)-(C5) on the three configurations, REVIEW PASS, exit 0 (about 40 s)
python3 review.py --mutate=m0            # K1: (C3) ratio 10 at k = 0, (C5) fails with my own t1, exit 1
python3 review.py --mutate=drop_mu_m     # K2: (C3) ratio inf at k = 1, exit 1
python3 review.py --mutate=sign          # K3: (C4) relative difference 1.98, exit 1
python3 compare.py                       # (T1)-(T4); exit 1, (T4) fails at two printed interval ends (about 18 s)
python3 compare.py --config=centre1.05 --mutate=widen   # control of (T4), exit 1
```

`run_i354.sh` and `run_i354_compare.sh` in `I354-mac/` run all of these and the certificate's four commands. Times are
on a MacBook Air (M5) at nice 10.

**Not done.** This review's code has not itself been reviewed. Only M = 1 with A = 2.72, ω = ω∞ and the three
configurations was checked. The general-M norms of §2.7's step 3 (m₀ = 2ρ‖F‖₁, q = (s² + m²)/2, ω_M = Mω) were not.
The audit covers k ≤ 40 numerically; the derivation in §8.1 covers every k.

## 9. Lemma S(3) and lemma 6b₀(3), checked independently

Issue #354, part 2a; item 6 of §1, first half (the 183 discs of lemma 6b₁(3) are not part of it). **Claim under
review** ([proof/A_lemmas_M.md](../proof/A_lemmas_M.md) §3, with [proof/A_certify.md](../proof/A_certify.md) §4.4,
§11.3 and §11.4): for every x in the box X₆ = x̂ ± 10⁻⁶ around the M = 3 zero x̂, (S) the truncated M = 3 system has a
solution Y_N + η on D = {z : 1/z ∈ U₀ + K}, R₊ = 0.1² = 0.01, U₀ = √2/R₊, K = {−3π/4 ≤ arg w ≤ 0}, by a contraction
with plain splitting, kernel rate a_eff = √2/4 − kR₊/2 on the fast rows, k = 20 and N = 53 (stored: contraction
≤ 0.8252); (O) the old sector lemma holds on the rays |arg ξ − 3π/8| ≤ 0.2, |ξ| ≤ 0.1, with the diag splitting
(stored: 0.5408); and so (6b₀) y⁺ is analytic for 0 < |ξ| ≤ 0.0624, 0 ≤ arg ξ ≤ 3π/8 (|u| ≥ 1/(R₊ sin 0.4) = 256.8,
g₀ = 257), and on the real segment 0 < ξ ≤ (R₊/√2)^{1/2}. Written 2026-12-17 by Claude (Anthropic) under Nathan
Moinvaziri's direction, by the agent of §8, which had not worked on lemma S or read its code. Not reviewed.

### 9.1 Protocol, fixed before the run

- **Independence.**
  - **Read:** A_lemmas_M.md §1, §2.1–2.2, §3 and §8; A_certify.md §2–3, §4.4, §11.1, §11.3 and §11.4;
    `solver/inner_stokes/inner_np.py` (the truncated system the solvers integrate, sha256 970c7652…); the stored
    outputs `lemmas_M_runs/lemma6_sector_M3_rp0.1_1e-6.{json,log}` (7a84641d…, 41a1dbbf…), `lemmaS_scan_M3.log`,
    `mutations_cheap.log`; `step5_inventory.py`'s sector steps; issue #354.
  - **Not opened** until this review's numbers are committed: `lemma6_sector_M.py`, `lemma6_sector.py`,
    `fixed_point.py`, `fixed_point_M.py`, `fixed_point_M_b.py`, `lemma6_usys*.py`, `series_arb.py`, `residual_poly.py`.
  - **Inputs:** x̂ from `lemmas_M_runs/zero_M3.json` (d9936273…), the four decimals (2.726475886, 1.015603095,
    0.144419478488, 0.011087425887); X₆ = x̂ ± 10⁻⁶ in each, real. ω∞ = 2π/1.64389375. N = 53 and k = 20 as the log
    prints them.
- **Method, own** (`solver/proof/review_354/sector_m3/`; mpmath 1.3.0 `iv` at 256 bits, no python-flint).
  - The system in (P, V, C) is derived again from `inner_np.Inner.rhs`, with its two-step projection [[CÊ]P].
  - The series recursion for P_j, V_j, C_j (j < N) is derived from that system and run in interval arithmetic over
    X₆ and at x̂. The residual numerators are full interval polynomial products of the truncated series.
  - Majorants are polynomials in r = |t| with nonnegative upper coefficients, kept per named group of each Lipschitz
    entry, with the ball's terms (ρ/w_j) r^{k_j}. The inverse bounds are applied monomial by monomial: slow rows
    r^{m+1}/(m + 1); lemma S's fast rows R₊^{m+2−k}/a_eff (m ≥ k − 2), no slow alternative; the old sector lemma's
    fast rows min(R^{m+2−k}/a, R^{m+1−k}/(m + 1)) with a = −cos(3π/4 − 0.4)/2.
  - Norm max_i w_i‖η_i‖, Perron weights from my own matrix, made symmetric under μ ↦ −μ.
- **Pass criteria** (`review.py`, exit 1 if any fails).
  - **(P0) System.** My right-hand side, mapped to (D, S, C) in ξ, equals `inner_np.Inner.rhs` at 20 random points to
    10⁻¹² relative.
  - **(P1) Identity.** At x̂ (thin intervals) every residual numerator coefficient below its structural order (53 for
    p and v, 52 for c) contains 0 and is below 10⁻⁴⁵ of its scale; over X₆ each contains 0.
  - **(P2) Lemma S(3)** over X₆ at R₊ = 0.01, k = 20, N = 53: Λ_S < 1 and F + Λ_Sρ < ρ, every exponent admissible.
  - **(P3) Old sector lemma (3)** over X₆, diag, at k = 20, 30, 40: Λ < 1 and F + Λρ < ρ at one k at least; all
    reported.
  - **(P4) 6b₀ geometry** in intervals: D in polar form from 1/z ∈ U₀ + K; the covered radius in ξ, the real reach
    and 1/(R₊ sin 0.4) against the quoted 0.0624, 0.0841 and g₀ = 257. A quoted value outside the certified one is
    reported, not counted as a failure of the lemma.
  - **(P5) Term audit.** For each named group of each Lipschitz entry, its operator at η = 0 and x̂ on the test
    function t^{k_j}, by quadrature at sample points of D, is at most the group's majorant (ratio ≤ 1 + 10⁻⁹).
  - **(P6)**, after the comparison: each bound of the certificate equals or dominates mine, or the difference is
    explained. Every mismatch over 1% is reported, not fixed.
- **Controls**, each must exit 1 and stays runnable:
  - **(K1)** `--mutate=coef`: (2 + s) in −(2 + s)Q of the V equation times 1.1, everywhere in my code. (P0) must fail.
  - **(K2)** `--mutate=drop`: the group [[CÊ]P] dropped from the v rows' majorant. (P5) must fail.
  - **(K3)** `--mutate=rp`: R₊ = 0.13². (P2) must fail.
  - **(K4)** `--mutate=sector`: the old sector lemma's half-angle 0.2 widened to 0.45. (P3) must fail.
  - **(K5)** `--mutate=series`: P₊₃'s coefficient of order 5 times 1 + 10⁻⁶ after the recursion. (P1) must fail.
- **Output.** Logs to the raw-data repository, `I354-mac/sector_m3/`. The code and this section stay in the branch.

**The bounds, derived here** (the docstrings of `common.py`, `series.py`, `maj.py` and `geom.py` give them in full).
- *System.* From `inner_np.Inner.rhs` with z = ξ², D = ξP, S = zQ, V = Q − (1 + s)P: A_lemmas_M.md §1's equations,
  with [CÊP] read as [[CÊ]P] (inner_np projects C·Ê onto |ν| ≤ 4 before it multiplies by D) and W = V + [C₁Q],
  C₁ = C − 1.
- *Recursion* (P₀ = 2F, V₀ = 0, C₀ = 1): C_n = [CÊ]_{n−1}/(2n); V_n = 2(n − 1)V_{n−1} − [C₁Q]_n − [C₁W]_n
  + (2 + s)Q_{n−1} + (1 + s)W_{n−1} − [[CÊ]P]_{n−1}; P_n = (V_n + [C₁Q]_n)/(2n). Y_N keeps orders 0 … N − 1.
- *Residual numerators*, full products of the truncated series: num_p = V + [C₁Q] − 2zP′, num_v = V + [C₁Q] + [C₁W]
  + z(−(2 + s)Q − (1 + s)W + [[CÊ]P]) − 2z²V′, num_c = [CÊ] − 2C′; ρ_p = num_p/(2z), ρ_v = num_v/(2z²),
  ρ_c = num_c/2. They vanish below orders N, N and N − 1 by the recursion.
- *Groups* of the derivative of the non-principal right-hand side G at Y_N + η along d = (dp, dv, dc), each with its
  integrand numerator over 2t^a, dQ = dv + (1 + s)dp:

  | row | group | numerator | a |
  |---|---|---|---|
  | p | p_v | dv | 1 |
  | p | p_cq | [dc Q] + [C₁ dQ] | 1 |
  | c | c_lin | [dc Ê] + [C [P dp]] | 0 |
  | v | v_A | [dc Q] + [C₁ dQ] | 2 |
  | v | v_B | [dc W] + [C₁ (dv + [dc Q] + [C₁ dQ])] | 2 |
  | v | v_lab (plain only) | −(3 + 2s) dv | 1 |
  | v | v_lp | −(2 + s)(1 + s) dp | 1 |
  | v | v_wq | −(1 + s)([dc Q] + [C₁ dQ]) | 1 |
  | v | v_cep | [[dc Ê] P] + [[C [P dp]] P] + [[CÊ] dp] | 1 |

- *Majorants.* Each function is bounded on the domain by Σ_j |X_j| r^j (C₁ without order 0) plus the ball's
  (ρ/w_i) r^{k_i}; products and projected convolutions by the triangle inequality; scalars by their moduli. A unit
  d η_j is bounded by r^{k_j}, k_j = k (p, v) or k + 1 (c).
- *Inverse bounds*, per monomial c r^m of an integrand majorant: slow rows R^{m+1−k_i}/(m + 1) (m ≥ k_i − 1); lemma S's
  fast rows R^{m+2−k}/a_eff (m ≥ k − 2), from A_certify.md §11.3's kernel inequality, which was checked by hand here
  (c/|u| ≤ R₊/2 on U₀ + K: the disc where it fails touches the cone only at U₀); the old sector lemma's fast rows
  min(R^{m+2−k}/a, R^{m+1−k}/(m + 1)) for m ≥ k − 1 and 1/a for m = k − 2, a the least −cos(arg z)/2 on the sector,
  the diag kernel bounded by 1 on rays (real ω).
- *Contraction.* L_ij = Σ_groups, norm max_i w_i‖η_i‖, w = 1/x with x the Perron vector of L at η = 0, made symmetric
  under μ ↦ −μ. Λ = max_i Σ_j w_i L_ij/w_j, F = max_i w_i F_i, ρ = 2F/(1 − Λ₀), and L recomputed on that ball.
- *Geometry.* 1/z ∈ U₀ + K with K = {Im w ≤ 0, Im w ≤ Re w} is D = {re^{iθ} : 0 ≤ θ < 3π/4, r ≤ R₊ sin(θ + π/4)}, a
  disc of diameter R₊ through 0 cut by Im z ≥ 0. Its radius is at least R₊ sin 0.4 for θ ≤ 3π/4 − 0.4 (sin is concave,
  and sin(π/4) > sin 0.4) and R₊/√2 on the real axis.

### 9.2 Results (own numbers, committed before the comparison)

Logs and JSON records are in the raw-data repository, `I354-mac/sector_m3/` (`run_sector_m3.sh`), run 2026-12-17
08:42–08:45 UTC with the code at 265640aa, 50 s for the review with its point scan, 15–30 s per control.

**Lemma S(3) and lemma 6b₀(3) are confirmed by this review's majorant over X₆ = x̂ ± 10⁻⁶: lemma S contracts at the
certificate's settings, the old sector lemma contracts at k = 20, 30 and 40, and D together with the sector covers
Ω₀ with the quoted radius 0.0624 and g₀ = 257.** Every check (P0)–(P5b) passes, exit 0.

| lemma, over X₆ | settings | contraction Λ (at η = 0) | forcing F | ball ρ | F + Λρ | \|η\| at \|z\| = R |
|---|---|---|---|---|---|---|
| S(3), plain | R₊ = 0.01, k = 20, N = 53, a_eff = 0.253553 | 0.824320 (0.824315) | 4.41×10³⁵ | 5.02×10³⁶ | 4.58×10³⁶ | 5.0×10⁻⁴ |
| old sector, diag | rays 3π/8 ± 0.2, r₀ = 0.1, a = 0.187964, k = 20 | 0.611321 (0.611320) | 2.15×10³⁵ | 1.11×10³⁶ | 8.92×10³⁵ | 1.1×10⁻⁴ |
| old sector, diag | the same, k = 30 | 0.408645 | 2.15×10⁵⁵ | 7.27×10⁵⁵ | 5.12×10⁵⁵ | 7.3×10⁻⁵ |
| old sector, diag | the same, k = 40 | 0.306909 | 2.15×10⁷⁵ | 6.21×10⁷⁵ | 4.06×10⁷⁵ | 6.2×10⁻⁵ |

- *Lemma S at the point x̂* (`--scan`): Λ = 0.8263, 0.8243 and 0.9445 at k = 10, 20 and 30, and |η| ≤ 4.5×10⁻²⁷,
  5.4×10⁻²⁷ and 2.1×10⁻²⁶ at |z| = R. The stored scan (`lemmaS_scan_M3.log`) prints 0.8285, 0.8252, 0.9453 and
  9.2×10⁻²⁷, 1.1×10⁻²⁶, 4.3×10⁻²⁶.
- *Largest unweighted entries* of lemma S's L: v±3 ← p±3 4.441, v±1 ← p±1 1.319, v±1 ← p±3 0.8319. The stored log
  prints 4.44, 1.32 and 0.832.
- *Weights* (scaled to w_{v±3} = 1): p 31.03, 81.94; v 1, 2.846; c 314.3, 229.6, 346.1 (ν = ±4, ±2, 0). The stored
  ones, scaled the same way: 30.97, 81.27; 1, 2.840; 310.7, 226.6, 339.4.
- *The forcing over the box is wide.* The interval recursion over X₆ inflates the series: |P₅₂| ≤ 1.5×10⁹⁷ over the
  box against 5.2×10²⁸ at x̂. The factor R^{n−k} absorbs it at R₊ = 0.01: F over the box is 4.4×10³⁵ against
  4.7×10¹² at x̂, and Λ moves by 6×10⁻⁶. The stored F over the box is 1.148×10³⁴, 38 times smaller.
- *Geometry (P4).* (R₊ sin 0.4)^{1/2} = 0.0624033927 ≥ 0.0624; 1/(R₊ sin 0.4) = 256.7932 ≤ g₀ = 257; random points
  agree with D's polar form. **The real reach (R₊/√2)^{1/2} = 0.0840896415 lies below the quoted 0.0841**
  (A_lemmas_M.md §3.3, A_certify.md §11.4, by 1.0×10⁻⁵) and below the log's 0.08409 (by 3.6×10⁻⁷): both are rounded
  to nearest, not down. Reported, not counted as a failure (§9.1).

**Checks** (§9.1's criteria):

| check | bar | result |
|---|---|---|
| (P0) system | 10⁻¹² | right-hand side against inner_np 6.8×10⁻¹⁶; series at ξ₀ = 0.1e^{3iπ/8} against `series_at` (truncation 53) 2.0×10⁻¹⁷: PASS |
| (P1) identity | 10⁻⁴⁵ of scale at x̂ | worst 1.9×10⁻⁴⁸; first nonzero orders 53 (p), 53 (v), 52 (c); over the box every lower coefficient contains 0: PASS |
| (P2) lemma S(3) | Λ < 1, F + Λρ < ρ | 0.824320; 4.58×10³⁶ < 5.02×10³⁶: PASS |
| (P3) old sector lemma | one k | k = 20, 30, 40 all contract: PASS |
| (P4) geometry | quoted radius and g₀ | PASS, with the real reach reported above |
| (P5) term audit | ratio ≤ 1 + 10⁻⁹ | lemma S at 4 points of D: p_v 1.0000 (the equality 1/(2k) of C₀ = 1), p_cq 0.905, c_lin 0.855, v_lab 0.657, v_lp 0.657, v_wq 0.597, v_A 0.593, v_B 0.575, v_cep 0.412. Old sector lemma at 4 points: slow rows ≤ 0.9986 besides p_v's equality, v rows 0.32–0.57: PASS |
| (P5b) groups | 10⁻⁶ | 1.2×10⁻⁹: PASS |

**Controls** (all required to exit 1):

| control | required | result |
|---|---|---|
| K1 `--mutate=coef` | (P0) fails | right-hand side 4.8×10⁻², series 3.0×10⁻³: exit 1. Lemma S of the mutated system still contracts (0.8519) |
| K2 `--mutate=drop` | (P5) fails | v_cep's actual against a majorant of 0 at v±3 ← p±3: exit 1 |
| K3 `--mutate=rp` | (P2) fails | Λ = 6.0×10⁶ at R₊ = 0.13²: exit 1. The label entry alone is 1.07 there; the inflated box series make the rest |
| K4 `--mutate=sector` | (P3) fails | a = −0.057 on the widened sector, refused: exit 1. (P4) fails too: 2d = 0.9 > π/4, so D's radius at θ = 0, R₊/√2, falls below R₊ sin 2d |
| K5 `--mutate=series` | (P1) fails | at x̂ 563 coefficients fail, first nonzero orders 5, 6, 5: exit 1. (P0) fails too (6.5×10⁻¹²). Over the box every coefficient still contains 0, so only the centre run catches it |

### 9.3 The comparison with the certificate

After the own numbers were committed (3705c0e6), the certificate's code was read: `lemma6_sector_M.py`,
`fixed_point_M.py` (`run_M`, `lipschitz_M`, `perron`, `wnorm`, `rate`, `a_rate`, `setup_M`), `lemma6_sector.py`'s
`intbound_strict`, and `fixed_point.py`'s `Maj`, `MD`, `poly_maj`, `intbound`, `residual_numerators` and `tail_maj`.
`compare.py` imports both codes and runs them at the certificate's settings over X₆ (code at 0c66f3b9, 75 s; raw
`I354-mac/sector_m3/compare.{log,json}`, a5bb7802f). Its tests (T1)–(T7) are listed in its docstring.

| quantity, over X₆ unless marked | certificate | this review | how they differ |
|---|---|---|---|
| lemma S contraction | 0.825221 | 0.824320 | +0.11 %: items 1, 2 and 5 below |
| lemma S, my L on the certificate's series, ball and weights (T1d) | 0.825221 | 0.824804 | the certificate's entry ≥ mine at all 133 |
| lemma S forcing F_i at x̂ (T2b) | | | certificate / mine 1.000000 to 1.003056 |
| lemma S forcing over X₆, each code's own series | 7.655×10³³ (v±3) | 4.413×10³⁵ (v±3) | 58–85 times per component: item 3 |
| lemma S forcing over X₆, the certificate's series (T1d) | | | certificate / mine 0.84 (p±3) to 1.006: item 4 |
| ball ρ | 4F/(1 − Λ₀) = 2.628×10³⁵ | 2F/(1 − Λ₀) = 5.02×10³⁶ | the convention (item 6) and F |
| \|η\| at \|z\| = R | 1.75×10⁻⁵ | 5.0×10⁻⁴ | 57.6 × ½, from F and ρ |
| old sector lemma at k = 20 / 30 / 40 (T7) | 0.6432 / 0.5765 / 0.5408 | 0.6113 / 0.4086 / 0.3069 | the certificate runs k = 40; item 1 |
| control R₊ = 0.13², k = 10, at x̂, N = 30 (T6) | 1.4590, fails | 1.4542, fails | |
| lemma S at x̂, k = 10 / 20 / 30 (scan) | 0.8285 / 0.8252 / 0.9453 | 0.8263 / 0.8243 / 0.9445 | |

**Term by term.**
1. **The certificate's majorant has one monomial.** `fixed_point.Maj` is K|t|^q. `Maj.__add__` keeps the lower power
   and folds the other term in as K R^{q − q_min}, and `poly_maj` puts a whole series at q = 0 with K = Σ|c_j|R^j,
   also C₁ and V, whose order-0 terms vanish. So each Lipschitz entry is one monomial at its lowest power when the
   kernel bound is applied. (T5) emulates this in this review's algebra on the certificate's series, ball and
   weights. It reproduces the old sector lemma's 133 entries to 4.3×10⁻⁹ and lemma S's to 10⁻⁶, but for four
   (item 2). The effects:
   - Slow rows divide every monomial by (q_min + 1), not by its own (m + 1). In lemma S, 69 entries exceed mine by
     more than 1 %, up to 8.4 % (c±4 ← p∓3), all in the p and c rows.
   - Lemma S's fast-row bound R^{m+2−k}/a_eff is linear in the monomials, so the folding costs nothing there: the v ← p
     entries agree to five digits (4.4413, 1.3190, 0.83193 against 0.83194).
   - The old sector lemma's fast rows fold to power k − 2, where only 1/a is admissible, and lose the slow-type bound
     R^{m+1−k}/(m + 1). At k = 40 that bound is the smaller one for every m ≥ k − 1 (1/40 < R/a = 0.0532). The v
     rows come out 2.16–2.20 times mine, and the contraction 0.5408 against 0.3069. With my v rows restricted to
     R^{m+2−k}/a (T1c), the certificate's are 0.47–1.00 of mine and the contraction is 0.5431 in its weights.
2. **The plain label term.** The certificate's (2 + s)Q + (1 + s)W bounds its v-derivative by |2 + s| + |1 + s|, mine
   (group v_lab) by |3 + 2s|. The ratio is 1.0063 at μ = ±1 and 1.0009 at μ = ±3. It makes the v±1 ← v±1 entries
   0.31 % larger and the v±3 ← v±3 entries 0.065 % larger, the four entries (T5) does not reproduce to 10⁻⁶.
3. **The series over X₆.** My interval recursion widens faster than arb's. At P₊₃ the half-widths are 1.5×10⁴
   against 2.0×10³ at order 5, and |P₅₂| ≤ 1.5×10⁹⁷ against 2.1×10⁹⁵ (T3). The point series agree to 1.5×10⁻⁴⁸
   relative, and mine at x̂ lies in the certificate's box series at every coefficient (T4). Through Q and W the wider
   series make 48 of my lemma S entries (v ← c, v ← v) exceed the certificate's, by at most 0.034 % (0.009 % on the
   certificate's ball, T1b). On the certificate's series none does (T1d, least ratio 1 + 9×10⁻¹⁰). The same widths
   make my forcing 58–85 times the certificate's per component.
4. **The forcing.** At x̂ the certificate's F_i are 1.000000–1.003056 of mine: the v rows are equal, and the p and c
   rows are larger by item 1's folding. Over X₆, from the same series, the residual numerators of the two codes
   intersect at every coefficient (T2c, none disjoint). The certificate's are 0.83–0.91 of mine in size on the p rows,
   0.89–1.00 on the v rows and equal on the c rows: FLINT's polynomial products enclose the same polynomials more
   tightly than my sums of interval products. The certificate's F_i are then 0.84 (p±3) to 1.006 of mine. Both enclose
   the same polynomial, so the smaller is a tighter valid bound, not a missing term. Over X₆ the forcing is set by these
   widths in both codes, about 10²¹ times its value at x̂, and the factor R^{n−k} absorbs them at R₊ = 0.01.
5. **The weights.** Lemma S's agree to 0.2–2 % (the c rows differ most). Each code's contraction is within 10⁻⁵ of its
   matrix's spectral radius (0.825211 and 0.824315), so both weightings are close to optimal. The certificate's matrix
   in my weights gives 0.8354, and mine in its weights 0.8248. The old sector lemma's weights differ as its matrices
   do.
6. **The ball.** The certificate takes ρ = 4F/(1 − Λ₀), this review 2F/(1 − Λ₀). Each then checks F + Λρ < ρ with L
   recomputed on its own ball.

**What the two share.**
- The statements and constants of A_lemmas_M.md §3 and A_certify.md §4.4 and §11.3–11.4: D, a_eff = √2/4 − kR₊/2, the
  old sector lemma's rate and kernel bounds, the weighted max norm with Perron weights made symmetric, and the test
  F + Λρ < ρ.
- The inputs: x̂ (the certificate's `ZEROS[3]` holds the decimals of `zero_M3.json`), ω∞ = 2π/1.64389375, X₆,
  R₊ = 0.01, k = 20, d = 0.2, r₀ = 0.1, and N = 53, which this review read from the log and the certificate picks by
  optimal truncation.
- The system, from two sources: this review derived it from `inner_np.py`, and the certificate's is in
  `series_arb.py` and `fixed_point.py`. The two series agree to 1.5×10⁻⁴⁸ (T4).
- Python 3.14.7 and numpy: each code's Perron vector is a float eigenvector. The weights are free parameters of the
  norm, so an error in them cannot make a bound invalid.
- Not shared: the arithmetic (mpmath `iv` against python-flint arb), the recursion, the residual products, the
  majorant algebra and its representation, the kernel bounds' code and the geometry checks. `compare.py` imports both
  codes by design and is part of neither check.

**The certificate's own commands, rerun** from `solver/proof/` of this branch with python-flint 0.9.0 and FLINT 3.6.0
(raw `I354-mac/sector_m3/cert_*`, 91acfd8fa; `cert_exit_codes.txt`):

| command | exit | against the stored output |
|---|---|---|
| `lemma6_sector_M.py --M=3 --rp=0.1 --k=20 --box=1e-6 --Z=0.004489 --json=…` | 0 | JSON equal; log equal but for one line's wording (§9.4 item 4) |
| `lemma6_sector_M.py --M=3 --scan --json=…` | 0 | log and JSON equal but for the timings |
| `mutations_M.py`'s `S_series_M3` (`--M=3 --rp=0.1 --k=20 --mutate=series`) | 0: caught | as `mutations_cheap.log` |
| `S_series_M3_box` (the same with `--box=1e-6`) | 0: caught | as `mutations_cheap.log` |
| `S_control_rp` (`--M=3 --rp=0.13 --k=10`), the docstring's control | 2: fails | as `mutations_cheap.log`; contraction 1.4590 |

### 9.4 Discrepancies and observations (reported, not fixed), and the verdict

1. **The real reach 0.0841 is rounded up.** (R₊/√2)^{1/2} = 0.0840896415. A_lemmas_M.md §3.3 (lemma 6b₀(3)) and
   A_certify.md §11.4 (lines 1238 and 1394) quote 0.0841, and the log prints 0.08409 (`.5f`, rounded to nearest).
   The points 0.0840896 < ξ ≤ 0.0841 are not in D. Nothing downstream uses them: the flat estimate stops at
   ξ_a = 0.067. Fixed after this review: the three places now quote 0.0840, rounded down. The log line is unchanged.
2. **The old sector lemma runs at k = 40, not 20.** `sector_old_M` takes its k from `run_M`'s centre run, which caps
   it at 40 (`kcap`). The log does not print it, and A_lemmas_M.md §3.3's table puts 0.5408 in the row whose k column
   says 20. At k = 20 the certificate gives 0.6432 (T7). Every k of 20, 30 and 40 passes in both codes. Fixed after
   this review: the table's column and the summary line now say k = 40 (`fixed_point_M_table_M3.log` prints k 40).
3. **The one-monomial majorant is loose on the old sector lemma's fast rows**: 0.5408 where per-monomial bounds give
   0.3069 (§9.3 item 1). It is valid, with margin.
4. **The stored log's structural-order line predates #1155's exact-order check.** It reads "(structural, >= N - 1:
   True)", and the code now prints "(structural, N for p and v and N - 1 for c: True)". Every number is equal.
5. **§9.2's "38 times smaller"** compares weighted forcings whose weights are scaled differently (the certificate's
   least weight is 1.5, mine 1). Per component the certificate's forcing over X₆ is 58–85 times smaller than mine
   (§9.3 item 3).
6. **Not covered here:** the flat estimate (lemma 6a's step 1), which `lemma6_sector_M.py` runs with the same
   `lipschitz_M` and a third kernel bound, and lemma S(5). This review's code has not itself been reviewed.

**Verdict. Lemma S(3) and lemma 6b₀(3) are confirmed by a second implementation over X₆ = x̂ ± 10⁻⁶.** Every
acceptance item passes:
- This review's majorant certifies both at the certificate's settings (§9.2).
- On the same series, ball and weights, each of the certificate's 133 Lipschitz entries, in both lemmas, equals or
  exceeds mine (T1d). Its forcing does at x̂ and is a tighter enclosure of the same polynomial over X₆ (§9.3 item 4).
  Every difference over 1 % is explained in §9.3, and the emulation (T5) reproduces the certificate's matrices.
- Five planted errors make this review fail, each with exit 1 (§9.2).
- What the two share is listed in §9.3.

**Edits made here.** A_lemmas_M.md's opening summary, §3.3's certified paragraph and its review summary (§6.1) now
say that lemmas S(3) and 6b₀(3) have a second implementation, and that the flat estimate and lemma S(5) have none.
PROOF_QUEUE.md's P2 row and its P2 plan mark them done. **Proposed text, not edited here:**
- A_lemmas_M.md §3.3, lemma 6b₀(3): "on the real segment up to 0.0840" (or "(R₊/√2)^{1/2} = 0.08408…") for "up to
  0.0841"; the same in A_certify.md §11.4 (lines 1238 and 1394) for M = 1; and `lemma6_sector_M.py`'s log line
  rounded down.
- A_lemmas_M.md §3.3's table: "old sector lemma (diag, k = 40)" in the column header, or a note under it.

### 9.5 Reproduce

From `solver/proof/review_354/sector_m3/`, with mpmath 1.3.0, and python-flint 0.9.0 for `compare.py`:

```
python3 review.py --scan                 # (P0)-(P5b) and lemma S at x^, exit 0 (about 50 s)
python3 review.py --mutate=coef          # K1: (P0) fails, exit 1
python3 review.py --mutate=drop          # K2: (P5) fails, exit 1
python3 review.py --mutate=rp            # K3: (P2) fails, exit 1
python3 review.py --mutate=sector        # K4: (P3) and (P4) fail, exit 1
python3 review.py --mutate=series        # K5: (P1) and (P0) fail, exit 1
python3 compare.py                       # (T1)-(T7) against the certificate, exit 0 (about 75 s)
```

`run_sector_m3.sh` in `I354-mac/sector_m3/` runs the review and its controls; that folder's README gives the
certificate's commands as they were run. Times are on a Mac (Mac17,3) at nice 10.

## 10. Lemma 6b₁(3)'s disc certificates and covering, checked independently

Issue #354, part 2b; item 6 of §1, second half. **Claim under review** ([proof/A_lemmas_M.md](../proof/A_lemmas_M.md)
§5): for every x in X = p̂ ± 1.1×10⁻⁹ (p̂ the point certificate's centre, `ray.json`'s `x`), y⁺ extends analytically to
an open set containing A₁ = {25 ≤ |u| ≤ 260, −3π/4 ≤ arg u ≤ 0}, by 183 discs of lemma D (A_certify.md §12.2) in 12
rows, glued by lemma G with C1–C8 (§12.3) and C8's outer radius u₁ = max(260, g₀) = 260. This is §3 and §4 done again
at M = 3. Written 2026-12-17 by Claude (Anthropic) under Nathan Moinvaziri's direction, by the agent of §8 and §9,
which had not worked on lemma 6b₁ or read its code. Not reviewed.

### 10.1 Protocol, fixed before the run

- **Independence.**
  - **Read:** A_lemmas_M.md §1 and §5 (lines 745–1079), A_certify.md §11.4 and §12, A_M_review.md's 6b₁ lines, this
    note's §3, §4 and §9, issue #354. From `lemma6_usys_M.py`, only its module docstring, `SysUM`'s docstring and the
    signatures of `SysUM`, `rhs` and `lin` (the state order and κ = 100), to call `SysUM.rhs` in (D0).
  - **Seen of the stored outputs before this protocol:** `ray.json`'s layout (`x`, `h`, `rho`, `starts`, `sets` with
    c, Q, q, cV, QV, qV, dx, `legs`), the start boxes' radii and the w and A balls; from the row files ρ_j, r_j, n_j,
    the disc counts, every row's disc-0 box radius, and row 11's records of discs 0–2 (Λ 0.1788, 0.1783, 0.1724; sup
    7.54, 6.69, 5.59; box radius 5.0×10⁻⁷ to 5.7×10⁻⁷); A_lemmas_M.md §5.3's row maxima.
  - **Not opened** until this review's numbers are committed: `lemma6b1_disc_M.py`, `lemma6b1_cover_M.py`,
    `lemma6b1_estimate_M.py`, `lemma6b1_disc.py`, `lemma6b1_estimate.py`, the body of `lemma6_usys_M.py`, the stored
    check output `lemma6b1_check_M3_cert.json` and the `cover_M3_cert_*` logs.
- **Code, own** (`solver/proof/review_354/discs_m3/`). `disc_m3.py` extends the M = 1 review's `p2c_disc.py` (§4) to M
  odd harmonics, and `cover_m3.py` is §3's `p2c_cover.py` generalized. Both M = 1 scripts were written without the
  certificate's code, and this review shares their design with them.
  - The system is A_lemmas_M.md §1 in u = 1/z, state (P_μ, V_μ for μ = −3, −1, 1, 3; κ(C_ν − δ_ν0) for
    ν = −4, …, 4), κ = 100, with [CÊP] as [[CÊ]P] (§9.1).
  - Lemma D, in python-flint 0.9 balls at 192 bits, as §4.1: Taylor coefficients by Picard rounds on series (here of
    growing length, one coefficient fixed per round), the defect in cleared form as an exact polynomial, Lipschitz
    bounds by forward derivatives over B × the z-ball × the w ball, Perron weights, and b raised until it closes.
- **Inputs.**
  - **The 12 start-ray discs (k = 0)** take the stored row-start boxes (`ray.json` `starts`, 13 states and the w
    ball), exactly. A certificate there holds for every x ∈ X, given only that the certificate's ray run is right.
  - **The 171 arc discs** have no stored box (the M = 3 covering keeps no inputs, A_lemmas_M.md §5.3). Their box
    here is m_jk ± (2 β_jk + 10⁻¹⁵) on each axis, with β_jk the stored box radius (`row_JJ.json` `box_rad`) and
    w from the row's start box.
  - **m_jk is this review's y⁺(c_jk; p̂)**, not rigorous: Taylor steps of order 48 at 192 bits, from the stored
    centre trajectory's set at s₀ (`sets['0']['c']`, the sector lemma's start value at p̂) inward along the ray to
    s_j (chords ≤ 2), then along the arc |u| = ρ_j through the disc centres (chords ≤ min(r_j/4, 3)).
  - **What a certificate on such a box covers.** Lemma D on every initial value in m_jk ± (2β_jk + 10⁻¹⁵). That
    box contains the certificate's box at c_jk, and so the claim for every x ∈ X at that disc, if (i) each axis
    radius of the certificate's box is at most β_jk, (ii) that box contains y⁺(c_jk; p̂), its own claim, and (iii)
    |m_jk − y⁺(c_jk; p̂)| ≤ 10⁻¹⁵ on each axis. (i) is read from the field's name; at k = 0 each β_j0 exceeds the
    stored start box's largest axis radius on all 12 rows. (iii) is checked by (D1), not proven. The factor 2 is §4.4's
    smallest containing box, fixed here beforehand.
- **Pilot, then all.** First the 12 ray discs and the reconstruction check (D1), timed. If the forecast for all 183
  discs exceeds 3 hours of one process, the run stops there and moves to a runner machine. Otherwise all 183 at nice 10.
- **Pass criteria** (exit 1 if any fails).
  - **(D0) System.** My right-hand side against `lemma6_usys_M.SysUM.rhs` at 10 random points, relative ≤ 10⁻⁴⁰. At
    M = 1, my code on discs (0, 0) and (11, 0) of `lemma6b1_runs/` (stored inputs) certifies both, with Λ equal to
    `p2c_disc.py`'s, run beside it, to 10⁻⁶ relative.
  - **(D1) Inputs and reconstruction.** 12 rows, 183 discs, h = 1.1e-9 and ρ_j equal in every file; the centre
    trajectory's w equals ω∞ p̂₂ (ω∞ = 2π/1.64389375) to 10⁻⁴⁰, and every row's w ball contains ω∞(p̂₂ ± 1.1×10⁻⁹).
    On the ray, my value at each s_j lies within the stored centre set's bound ‖Q q‖_∞ of its c and inside the stored
    start box. On the arcs, a second integration at half the chord and order 40 agrees at every disc centre to 10⁻³⁰.
  - **(D2) Discs.** All 183 certify on these inputs: Λ < 1, the defect's low coefficients contain 0, b closes. Λ and
    the bound M = max_j M_j are recorded per disc.
  - **(D3) Covering**, as §3.1's G1–G6 with g₀ computed in intervals as the integer above 1/(R₊ sin 0.4), R₊ = 0.01,
    G₀ = {|u| > g₀, −3π/4 − 0.4 < arg u < 0}, and C8 (in G3) with u₁ = max(260, g₀); G4's cells cover [25, u₁]. Run
    twice: with the stored flags, and with this review's verdicts in their place (`--verdicts`).
  - **(D4)**, after my numbers are committed: Λ and M disc by disc against the stored rows, and the counts against
    the certificate's check output. Every disc whose verdict differs, or whose Λ differs by more than 1 %, is
    explained.
- **If a disc fails (D2)**, it is reported as §4.4 reported disc (11, 1) at M = 1, and rerun outside the protocol at
  β_jk + 10⁻¹⁵ and at 10⁻¹⁵ to locate the cause.
- **Controls**, each must exit 1:
  - **(K1)** A too-large disc: disc (11, 0) on its stored box with radius 16. The root-test singularity distance at
    25e^{−3iπ/4} is 12.7 (A_lemmas_M.md §5.3, numerical evidence), so that singularity lies within 12.7 + 1.98 = 14.68
    of c₁₁,₀ = 26.98e^{−3iπ/4}, inside the disc.
  - **(K2)** The sign mutation: the defect with the fast term's sign flipped (V_u = +V/2 + …) on the 12 ray discs,
    the Taylor coefficients with the true equation. No disc may certify.
  - **(K3)** `cover_m3.py --plant=drop`: tile (5, 6) left out.
  - **(K4)** `cover_m3.py --plant=gap`: row 3's α = 0.49 Δφ.
  - **(K5)** `cover_m3.py --plant=droprow0`: row 0 left out, so C8 fails (b₁ = 249.76 < u₁ = 260).
  - **(K6)** `disc_m3.py --checkeq --mutate=coef`: (2 + s) in −(2 + s)Q times 1.1; (D0) must fail.
- **Output.** Logs and JSON records to the raw-data repository, `I354-mac/discs_m3/`. Code and this section stay in the
  branch.

### 10.2 Results (own numbers, committed before the comparison)

Logs and records are in the raw-data repository, `I354-mac/discs_m3/` (26d22afb8; `run_discs_m3.sh`), run 2026-12-17
09:28–09:38 UTC with the code at 2e21617c, python-flint 0.9.0 and FLINT 3.6.0, at nice 10 on a Mac (Mac17,3).

**All 183 discs certify on the protocol's inputs. The covering check passes, on the stored flags and on this review's
verdicts. All six controls fail, each with exit 1.**

- **Pilot.** The 12 ray discs took 3 s, 0.1 to 0.3 s each. A reconstruction step took 0.098 s, which forecast 143 s for
  the 1456 steps of the reconstruction and 170 s for its check at half the chord. That is far below 3 hours, so the
  full set ran here: the reconstruction and its check in 338 s, the 183 discs in 51 s.

| check | bar | result |
|---|---|---|
| (D0) system | 10⁻⁴⁰ | worst relative difference against `SysUM.rhs` 2.4×10⁻⁵⁸: PASS |
| (D0) M = 1 | Λ to 10⁻⁶ | discs (0, 0) and (11, 0) of `lemma6b1_runs/` certify, Λ 0.1698887826 against `p2c_disc.py`'s 0.1698887853 (1.6×10⁻⁸, the Perron iteration's count) and 0.4396800336 against the same: PASS |
| (D1) inputs | | 12 rows, 183 discs, h = 1.1e-9 and ρ_j equal in every file; the centre's w is 2.5×10⁻⁵⁷ from ω∞ p̂₂; every row's w ball contains ω∞(p̂₂ ± 1.1×10⁻⁹): PASS |
| (D1) ray | inside ‖Q q‖_∞ | my values at s₁ … s₁₁ lie 2.9×10⁻²⁵ to 1.2×10⁻²³ from the stored centres c_j, whose set bounds are 3.7×10⁻¹⁵ to 4.2×10⁻¹², and inside every stored start box: PASS |
| (D1) arcs | 10⁻³⁰ | half the chord at order 40 against order 48: 1.3×10⁻⁴⁵ on row 11, 1.5×10⁻⁴⁹ on row 10, at most 1.7×10⁻⁵⁵ on rows 0–9: PASS |
| (D2) discs | all 183 | 183 of 183 certified; b closes in at most one raise; largest Λ 0.2539, at (10, 1): PASS |
| (D3) covering, stored flags | G1–G6 | 1/(R₊ sin 0.4) = 256.793246, so g₀ = 257 and u₁ = 260; 183 tiles, smallest G2 margin r² − d² = 9.43, G4 8930 cells and none bisected, G5 579 pieces and 461 proven links (396 in spanning trees): PASS |
| (D3) covering, own verdicts | G1–G6 | the same: PASS |

Per row (`own_summary.txt`). The input radius of an arc disc is 2β_jk + 10⁻¹⁵; at k = 0 it is the stored start box's.

| row | ρ_j | r, n | discs | max Λ (at k) | max M | largest input radius | disc time |
|---|---|---|---|---|---|---|---|
| 0 | 262 | 24, 70 | 25 | 0.1851 (10) | 0.151 | 3.6×10⁻⁹ | 8.4 s |
| 1 | 235.36 | 24, 70 | 23 | 0.1877 (9) | 0.191 | 3.7×10⁻⁹ | 7.7 s |
| 2 | 208.72 | 24, 70 | 20 | 0.1910 (8) | 0.248 | 4.3×10⁻⁹ | 6.7 s |
| 3 | 182.08 | 24, 70 | 18 | 0.1955 (7) | 0.336 | 5.2×10⁻⁹ | 6.0 s |
| 4 | 155.44 | 24, 70 | 16 | 0.2020 (7) | 0.481 | 6.5×10⁻⁹ | 5.3 s |
| 5 | 128.80 | 24, 70 | 13 | 0.2124 (5) | 1.85 | 8.4×10⁻⁹ | 4.3 s |
| 6 | 102.16 | 24, 70 | 11 | 0.2313 (5) | 15.9 | 1.2×10⁻⁸ | 3.6 s |
| 7 | 79.60 | 16, 60 | 13 | 0.1906 (6) | 1.42 | 2.1×10⁻⁸ | 2.7 s |
| 8 | 61.84 | 16, 60 | 10 | 0.2212 (2) | 5.52 | 4.3×10⁻⁸ | 2.1 s |
| 9 | 47.14 | 10, 50 | 12 | 0.1816 (3) | 2.97 | 1.0×10⁻⁷ | 1.6 s |
| 10 | 36.04 | 10, 50 | 10 | 0.2539 (1) | 19.3 | 3.0×10⁻⁷ | 1.3 s |
| 11 | 26.98 | 6, 50 | 12 | 0.1799 (1) | 7.54 | 6.8×10⁻⁵ | 1.6 s |
| all | | | 183 | 0.2539 | 19.3 | 6.8×10⁻⁵ | 51 s |

**Controls** (all required to exit 1):

| control | required | result |
|---|---|---|
| K1 disc (11, 0), radius 16 | not certified | Λ = 5.4×10²², exit 1. My root test on the order-50 coefficients there gives a radius of about 8.6 (numerical evidence) |
| K2 sign of the fast term | 0 of 12 | 0 of 12: the V₋₃ defect does not vanish at order 0 on any ray disc, exit 1 |
| K3 tile (5, 6) dropped | FAIL | G3: row 5's tiles 5 and 7 do not overlap; G4: 11772 cells near \|u\| = 133, arg u = −1.162 in no disc; G5: tile (5, 7) has no partner and tile (6, 5)'s meeting set is not shown connected. Exit 1 |
| K4 row 3's α = 0.49 Δφ | FAIL | G3: every pair of consecutive tiles of row 3 fails to overlap; G5: 32 failures. Exit 1 |
| K5 row 0 dropped | FAIL | C8: the outermost band ends at b₁ = 249.76, not past u₁ = 260; G5: tile (1, 0) has an empty meeting set; G4 hits its cell cap. Exit 1 |
| K6 (2 + s) times 1.1 | (D0) fails | relative difference 0.20, exit 1 |

- **K3 matches §3's M = 1 result** in place and kind: the same three failures at the same tile.
- **The stored ray centres c_j are not the trajectory itself.** They lie about 10⁻²³ from my values, while the set's
  bound ‖Q q‖_∞ allows 10⁻¹⁵ to 10⁻¹². Both agree with a Lohner set whose centre is a nearby point.
- **What the arc certificates cover.** Lemma D on m_jk ± (2β_jk + 10⁻¹⁵), and through (i)–(iii) of §10.1 the
  certificate's box. (iii) rests on (D1): my values agree with the certificate's ray centres to 10⁻²³ and with
  themselves at two step sizes to 10⁻⁴⁵.

### 10.3 The comparison with the certificate

After the own numbers were committed (41acdb20), `compare_m3.py` set the stored rows beside this review's records
(`compare_m3.log`, `compare_m3.json`). Then the certificate's code was read: `lemma6b1_disc_M.py`,
`lemma6b1_cover_M.py`'s `row_run` and `maxrad`, `lemma6b1_disc.py`'s `perron_weights`, `box_add` and `up`,
`validated_int.rad_of`, and the definitions of `lemma6b1_cover.py`'s tiles and G₀. `diag_m3.py` runs the diagnostics
below, outside the protocol (raw `diag_*.log`, adac93a56).

| quantity | certificate | this review |
|---|---|---|
| discs certified | 183 of 183 | 183 of 183, every verdict equal |
| largest Λ | 0.2451, at (10, 1) | 0.2539, at (10, 1) |
| Λ, this review's against the certificate's | | −1.9×10⁻⁴ to +3.6×10⁻² relative; within 1 % at 182 discs and within 0.1 % at 176 |
| largest M | 7.54, at (11, 0) | 19.3, at (10, 1) |
| M on rows 0–4, 7, 9 and 11 | | equal to 0.6 % (to four digits on rows 0–4, 7 and 9) |
| covering (`lemma6b1_check_M3_cert.json`) | ok, 183 tiles, 579 pieces, 461 links | ok, 183 tiles, 579 pieces, 461 links |

**Disc by disc.**
1. **The certificate's Λ is slightly above the spectral bound, by its weights.** `perron_weights` takes
   ω_i = 1/(v_i + 10⁻⁶ max v), and the Perron vector's least entry is 4×10⁻⁷ to 1.5×10⁻² of its largest here. On the
   12 ray discs, my Lipschitz matrices with that rule give the stored Λ to at most 6×10⁻⁹ relative on rows 0–3 and
   3×10⁻⁵ on rows 4–11, while my own weights give 2.6×10⁻⁵ to 9.7×10⁻⁵ less (`diag_weights.log`). That accounts for
   the uniform offset of −1×10⁻⁴ on discs where the inputs agree. Any positive weights are valid, so this is a valid
   bound, looser by at most 10⁻⁴.
2. **The one disc past 1 %, (10, 1), is the input box.** Its stored box radius, 1.51×10⁻⁷, is the row's largest, and
   my input is twice that in every component. Rerun outside the protocol (`diag_infl.log`):

   | input of (10, 1) | radius | Λ | M |
   |---|---|---|---|
   | protocol, 2β + 10⁻¹⁵ | 3.0×10⁻⁷ | 0.2539 | 19.3 |
   | β + 10⁻¹⁵ | 1.5×10⁻⁷ | 0.2490 | 10.1 |
   | 10⁻¹⁵ | 10⁻¹⁵ | 0.2448 | 5.676 |
   | the certificate | 1.51×10⁻⁷ | 0.2451 | 5.681 |

   The six other discs past 0.1 % ((11, 1) +0.91 %, (10, 2) +0.27 %, (8, 1) +0.18 %, (11, 2) and (11, 11) +0.14 %,
   (6, 1) +0.12 %) behave the same way. At the 10⁻¹⁵ input all seven lie below the stored Λ, by 6.7×10⁻⁵ to 1.2×10⁻³
   relative.
3. **M is larger here at 18 discs of rows 5, 6, 8 and 10, by up to 4.9 times**, at (6, 8). It is the input-size effect
   seen at M = 1 (§4.2, §4.3). A ball Picard iteration multiplies an input radius by about exp(r‖|F_y|‖). From the
   10⁻¹⁵ input to the protocol's, M grows by 4.5×10⁷ per unit of input radius at (10, 1) and 1.3×10⁹ at (6, 1)
   (`diag_infl.log`). This review inflates all 13 components by 2β, while the certificate's
   box has β only in its widest component (item 4). At the 10⁻¹⁵ input, M is equal to the stored one or below it
   ((6, 1): 1.25 against 4.69, where the certificate's own box adds its share).
4. **The stored box radii are the first-order spread of y⁺ over X, and no wider.** `diag_m3.py spread` carries the
   four parameter derivatives along this review's ray and arcs, by finite differences (δ = 10⁻²⁰ at 192 bits) from the
   stored derivative columns at s₀ (`sets['0']['cV']`), and forms Σᵢ |∂y/∂xᵢ| h per component and axis, h = 1.1×10⁻⁹
   (`diag_spread.log`, 637 s).
   - At all 183 discs the stored β_jk is 1.0091 to 1.0104 times the largest of these. The parameter radius of the
     stored ray states is the string ±1.11×10⁻⁹ (`dx`): `lemma6b1_cover.s_acb` prints the ball 0 ± 1.1×10⁻⁹ with
     its radius rounded up, and 1.11/1.10 = 1.00909. So the arcs restored from `ray.json` run over p̂ ± 1.11×10⁻⁹ ⊃ X,
     and their boxes exceed the linear spread over that by at most 0.13 %.
   - The stored start boxes, the hull at h = 1.1×10⁻⁹ before that rounding, exceed the spread in every component and
     axis, by 1.8×10⁻⁵ (row 2) to 3.0×10⁻⁴ of it at their tightest.
   - A box narrower than the spread could not contain y⁺(c; X), so this is a necessary condition, checked
     independently of the Lohner arc runs. It is a first-order estimate, not a proof.
   - On boxes shaped by the spread, m ± (spread + 10⁻¹⁵), my Λ is within 1.3×10⁻⁴ of the stored one at the six discs
     tried and M within 0.9 % (`diag_shaped.log`; (10, 1): 0.24514 and 5.681 against 0.24515 and 5.681). At twice
     the spread, Λ is within 1.2×10⁻³ and M up to 1.9 times the stored one. So the differences of items 2 and 3 come
     from the size and shape of this review's boxes, not from lemma D.
5. **The ray discs' inputs differ slightly.** The certificate's disc 0 takes the box of the ray's Lohner state after
   `lohner_restore` (radius 1.765×10⁻⁹ at row 0), this review the stored `starts` (1.750×10⁻⁹): two enclosures of the
   same set, the second over the rounded parameter radius of item 4. Λ agrees to 10⁻⁴. M agrees to four digits but at
   (6, 0), 6.109 against 6.155: row 6 gains about 10⁹ of M per unit of input radius (item 3), and the restored box's
   largest radius is 6×10⁻¹¹ wider there.
6. **Assumption (i) holds by the code.** `box_rad` is `maxrad`, the largest of max(real radius, imaginary radius) over
   the 13 states (`validated_int.rad_of`), so each axis radius of the certificate's box is at most β_jk.

**The covering.** The certificate's check (`lemma6b1_cover.check` through `lemma6b1_cover_M.py`) uses the same tile
formulas in binary floats (α_j = 0.6 Δφ_j, a_j = ρ_j − 0.6 r_j), G₀ with g₀ = "257" and the angle 0.4, and C8 with
u₁ = max(260, g₀). Its counts equal this review's, from code that shares none of it. With tile (5, 6) dropped it
fails with three failures ([A_M_review.md](../proof/A_M_review.md) §4), as K3 does here.

**What the two share.**
- The statements: lemma D and lemma G with C1–C8 (A_certify.md §12.2–12.3), the system of A_lemmas_M.md §1 in
  u = 1/z, and §5.2's g₀ and u₁.
- The inputs: `ray.json`'s start boxes (the 12 ray discs), its centre set at s₀ (the start of the reconstruction) and
  derivative columns at s₀ (the spread diagnostic only), and the row files' ρ_j, r_j, n_j, t_jk and β_jk.
- κ = 100 and the order of the state, read from `lemma6_usys_M.py`'s docstring, and `SysUM.rhs` as the reference
  of (D0).
- The ball arithmetic: python-flint 0.9.0 and FLINT 3.6.0 (acb, acb_series, acb_poly), in both implementations. A
  fault in FLINT's series products would reach both.
- The design of lemma D's computation as A_certify.md §12.2 states it (Picard on ball series, the defect's vanishing
  orders, the z-ball, Perron weights), and the M = 1 review's code (`p2c_disc.py`, `p2c_cover.py`), which this one
  extends.
- Not shared: the code. This review clears denominators in the defect where the certificate expands z to order
  J = n + 8 with a remainder ball, takes Lipschitz bounds by forward-mode series where it calls `SysUM.lin`, runs at
  192 bits against 128, and fixes one coefficient per Picard round. Its covering check shares no code with
  `lemma6b1_cover.check`.

### 10.4 Discrepancies and observations (reported, not fixed), and the verdict

1. **(10, 1)'s Λ is 3.6 % above the stored one** on the protocol's input, the only disc past 1 %. The cause is the
   input box (§10.3 items 2 and 4): on the thin input and on the spread-shaped one it agrees to 0.12 % and 0.004 %.
2. **M is larger here at 18 discs** of rows 5, 6, 8 and 10, up to 4.9 times. The same cause (§10.3 item 3).
3. **The certificate's Λ carries a uniform +10⁻⁴**, from its weights' regularization u = v + 10⁻⁶ max v (§10.3
   item 1). Valid.
4. **The arc runs cover p̂ ± 1.11×10⁻⁹, not ± 1.1×10⁻⁹**: the parameter radius was rounded up when the ray states were
   written (§10.3 item 4). This covers more than X; the claim is unchanged.
5. **This review's own code took two maxima of balls with Python's max**, which may pick a ball whose upper end is
   below another's by its radius (about 10⁻⁵⁰ here). Fixed during the comparison (`bmax`, the largest upper end); the
   rerun of all 183 discs gives the same records field for field (`all_bmax.log`). The M = 1 review's `p2c_disc.py`
   has the same pattern for Λ and is not changed here; its margins are far wider than such radii.
6. **Not covered here:** the Lohner arc runs that make the certificate's boxes. The arc discs' claim rests on (i)–(iii)
   of §10.1, and (iii) on this review's non-rigorous integration. Item 4's spread check is evidence for the boxes'
   width, not a proof that they contain y⁺. CAPD checked such flows at M = 5 (#189, #208); I found no such check at
   M = 3.

**Verdict. Lemma 6b₁(3)'s 183 disc certificates and its covering are confirmed by a second implementation.** Every
acceptance item passes:
- All 183 discs certify in this implementation (§10.2). The 12 start-ray discs do so on the stored boxes, so they are
  confirmed outright given the ray run. The 171 arc discs do so on boxes that contain the certificate's under (i)–(iii)
  of §10.1, where (i) holds by the certificate's code (§10.3 item 6) and (iii) rests on the integration of (D1).
- The covering check passes in this review's own code, with the stored flags and with its own verdicts, and its
  counts are the certificate's (§10.2, §10.3).
- Six planted errors make it fail, each with exit 1: a too-large disc, the sign of the fast term, a dropped tile, a
  gap, a dropped row and a scaled coefficient (§10.2).
- What the two share is listed in §10.3.

**Edits made here.** A_lemmas_M.md's opening paragraph, its summary table, §5.3 (a paragraph after lemma 6b₁(3)) and
§6.1's review summary now say that lemma 6b₁(3)'s discs and covering have a second implementation. PROOF_QUEUE.md's P2
row and P2 plan mark it done. C_selection.md said that "the disc covering of lemma 6b₁ has not been re-implemented
independently" (the Theorem A(M = 1) row of its §13.1 table and "Also not done" item 1). That was already out of date
since §3–4 (#991, #992) at M = 1. Both places now name the second implementations of §3–4 and §10.

### 10.5 Reproduce

From `solver/proof/review_354/discs_m3/`, with python-flint 0.9.0 and FLINT 3.6.0 and the raw-data repository cloned
beside this checkout; `OUT` is a task folder there (`I354-mac/discs_m3/` holds this review's):

```
python3 disc_m3.py --checkeq                               # (D0), exit 0
python3 disc_m3.py --checkeq --mutate=coef                 # K6, exit 1
python3 disc_m3.py --M=1 --checkm1 --out=$OUT              # (D0) at M = 1, exit 0
python3 disc_m3.py --discs=ray --out=$OUT                  # the pilot, 12 of 12, exit 0 (3 s)
python3 disc_m3.py --checkrecon --out=$OUT                 # (D1), writes recon_m3.json, exit 0 (about 340 s)
python3 disc_m3.py --discs=all --out=$OUT                  # (D2), 183 of 183, exit 0 (about 55 s)
python3 disc_m3.py --discs=11:0 --radius=16 --out=$OUT     # K1, exit 1
python3 disc_m3.py --discs=ray --mutate=sign --out=$OUT    # K2, 0 of 12, exit 1
python3 cover_m3.py --out=$OUT --tag=stored                # (D3), exit 0
python3 cover_m3.py --out=$OUT --tag=own --verdicts=$OUT/disc_m3_all.jsonl   # (D3) on the own verdicts, exit 0
python3 cover_m3.py --out=$OUT --plant=drop                # K3, exit 1
python3 cover_m3.py --out=$OUT --plant=gap                 # K4, exit 1
python3 cover_m3.py --out=$OUT --plant=droprow0            # K5, exit 1
python3 compare_m3.py $OUT/disc_m3_all.jsonl --json=$OUT/compare_m3.json    # (D4)
python3 diag_m3.py weights --out=$OUT                      # §10.3 item 1
python3 diag_m3.py infl --discs=10:1,11:1,10:2,11:2,11:11,8:1,6:1,6:2,6:8,5:1,5:2 --out=$OUT   # items 2 and 3
python3 diag_m3.py spread --out=$OUT                       # item 4, writes spread_m3.json (about 640 s)
python3 diag_m3.py shaped --discs=10:1,11:1,8:1,6:1,6:8,5:1 --out=$OUT     # item 4
```

`run_discs_m3.sh` in `I354-mac/discs_m3/` runs the protocol's part. Times are on a Mac (Mac17,3) at nice 10.

A `p2c_*.log` of `solver/proof/review_p2c/` cited here is in the raw-data repository (choptuik-large-d-raw) as
`I1318-moved/solver/proof/review_p2c/<name>.log`.
