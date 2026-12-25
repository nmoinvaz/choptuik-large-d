# Review of `--chain` of `nk_point.py` and of A_all_truncation.md 9.3 (#361, problem P2)

An independent review of commit 7ae929694 and of [A_all_truncation.md](A_all_truncation.md) 9.3 at b7898007a. I had not
seen the work and assumed it wrong. Nothing here says a result is new. This note is not reviewed. Status words as in
[AGENTS.md](../AGENTS.md). Check program: `solver/inner_conv/chain_review_check.py`. It shares with `Matrices` only the
float64 fields it reads and the program's `Point`, `bounds`, `weighted` and `gamma`, which it tests.

## 1. Verdict

**The claim stands for M = 3, 5 and 7, with the three changes as written.** I found no wrong bound. The reruns close
(M = 3: Z 0.7646, radius 1.6×10⁻¹⁸; M = 5: 0.7739, 2.5×10⁻¹⁸; M = 7: 0.8948, 9.3×10⁻¹⁸), the table of 9.3 is
reproduced, and matrices formed in 256 bits give a rounding error of at most 1.6×10⁻⁴ of the program's bound in 48
columns at each M (§4). *Certified* as before, by the trusted code of A_all.md with the cut, now with `--chain=1`.

Without the changes, at M = 5: no `--chain` does not close (errors 9.4, Z = 9.78, §4); change 3 left out does not close
(radius 3.2×10⁻¹¹, Z + Cr = 5327); change 2 left out still closes (the w column 0.46 against Z = 0.7739). So changes 1
and 3 are needed and change 2 is a sharpening. Ranked, the findings are two gaps and a few wordings:

| # | rank | finding | where |
|---|---|---|---|
| 1 | gap | `--chain=0` switches the option **on** (`"chain" in kw`); "off by default" holds only without the flag | §3 |
| 2 | gap | `rounding_check.py` passes with `gam_drop` and `wt_one` (exit 0); 9.3 says it "is what tests that bound" | §5 |
| 3 | gap | the proof of `gamma()` is one sentence: the step count, the 12, and the rounding of ρ, b, a are not argued | §2 |
| 4 | wording | third solution: of the printed error 6.2×10², 92% is the constant 10⁻¹³ of `errf`; the matrices' own bound is 41 | §6 |
| 5 | wording | 4.1×10⁻⁴ and 410 reproduce as 3.9×10⁻⁴ and 391; Δ errors differ in the third digit; "three minutes" is 1.5 | §6 |
| 6 | wording | "Their ω/ω∞ are …894 and …232" are midpoints of the CSV's boxes; "625" is 624, with no stated J_c and dN | §6 |
| 7 | wording | Z is the column j > J + 1 (`high`) at all three M, so `gam_drop` and `wt_one` leave Z unchanged | §5 |

No finding of the first rank (a ratio above 1, or a wrong bound). The program is unchanged by this review.

## 2. The mathematics

**Change 1, the bound of the rounding.** At D = ∞ (e = 0, so m_it = 0, h = 1) a column is formed from exact float64
operands: d = Y₁ unit column; δc[m] = (ρ/2m)(cd[m−1] + Σ_(l<m) T_E[m−1−l] δc[l]) with cd = T_c d; then
dZ = b ⊙ (T_c unit + T_Y δc) and P = a ⊙ (T_Z δc + T_c dZ). By the standard model a computed entry is the sum over paths
of the exact path value times a product of (1 + θ), each θ bounded by the depth of the sum it sits in. Counting:

- one step of `propagate`: a complex product (√2 γ₂, Higham 3.5), a sum over len(v) terms, the accumulation over d ≤ m
  (`mul`) and over l < m, and the scale ρ/2/m (two roundings). Depth ≤ len(v) + 2m + 4: each step is ≤
  √2 γ_(len(v)+2N₁+6) = 570 u at N₁ = 195. The program's g = g4(len(v) + N₁ + 6) = 857 u covers it, with room 1.5.
- what follows δc: product with Y, b (division 8 u, product √2 γ₂), a sum, product with c, a sum, a. About 610 u,
  against the program's 12 g4(len(o) + N₁ + 2) = 10 000 u. Room 16.
- a path of p steps has relative error ≤ (1 + g)^p (1 + g_post) − 1. For 0 ≤ g ≤ t and an integer p ≥ 0 the function (1
  + g)^p − 1 is convex in g and 0 at 0, so it is ≤ (g/t)((1 + t)^p − 1). That holds for each p, so p may differ from
  entry to entry; the sum over paths of |path| (1 + t)^p is what `weighted` forms (every step of `propagate`, the cd
  term included, is raised by 1 + t). g ≈ 10⁻¹³ ≤ t = ½. **Without convexity:** Part A of my check takes the maximum
  over p = 0 … N₁ + 1 of ((1 + g)^p (1 + g_post) − 1)/(1 + t)^p with my counts: 8.7×10⁻¹⁴ (at p = 1), `gamma()` is
  1.3×10⁻¹².
- all columns have the same recursion and the same bound. The w column has δc = 0 (p = 0, inside the 12). Columns
  |μ| > M are set to 0 in `bounds`; M₂ = M leaves no `wide` column; the columns j > J + 1 are bounded by norms, with no
  matrices and so no rounding.
- **not in the written argument** (finding 3): float(ρ) and float(w), a relative u per step and in b, a. They sit inside
  the room of 1.5 and 16; §4 shows it with the exact ρ.
- the float64 sums that form the bound (`weighted`, the product with gamma, the sums into Z) are not rounded upward.
  Each has a relative error ≤ 10⁻¹², covered by the two factors 1.01 of `gamma()` and the (1 + 10⁻¹²) of `top(…)`.
  Underflow does not matter: the smallest nonzero field entry is 2⁻¹²⁸, and a subnormal's absolute error is 10⁻³²³.

**Change 2, ω's column.** Its source is Z′ = −iμ/(2j + 2 + iμw) Z and G (`sweep`, j0 = None). With δc = 0 it is the
p = 0 case of the same chain, so `errV[-1]` is gamma times its weighted sum. `zw` drops `gam` from the factor of
XA·(norms), keeps 10⁻¹³ and 3|w − w₀|/w₀, and adds `errV[-1]` once (not times XA: the weights carry X′A). Sound.

**Change 3, the remainder of E.** Let c̃ solve for E_mid (E without its remainder Ee). Since I raises the power, ‖Tⁿ‖ ≤
xⁿ/n!, so ‖c̃_(>N)‖ ≤ λ^(−N−1) ‖c̃‖_λ ≤ λ^(−N−1) exp(ρλ‖E_mid‖_λ/2). For E = E_mid + R, ‖R‖ ≤ Ee, the difference δc = c
− c̃ solves δc = T_E δc + ½Iπ(c̃R), so ‖δc‖ ≤ e^x (ρ/2) e^x Ee: the last term of the line, **once, in the unweighted
norm, at every power and harmonic** (Ee contains the powers above N). The computed c is the cut of a partial sum, at the
tail plus the cut from c̃. So `Ee·λ^(N+1)` in the weighted norm counted Ee twice, and x with the remainder is larger
than needed, so safe. Sound, and needed: it takes c.e from 5.6×10⁻²⁶ to 4.3×10⁻³³ at M = 5 (E.e = 1.1×10⁻³⁴, λ^(N+1) to
10⁸⁶).

## 3. The code against the mathematics (the lines of 7ae929694)

| line | verdict |
|---|---|
| `RISE = 0.5`; `propagate`: `rf / 2 / m * (1 + RISE if s.ab else 1)` | right: read as `(1 + RISE) if s.ab else 1`; the cd term and the l-terms are both in `acc` |
| `gamma()` | right: `g4(len(o)+N1+2)·(2 m_it+12)` + `1.01·g4(len(v)+N1+6)/RISE`; `m_it` = 0 at D = ∞ |
| `weighted`: `assert s.e0 == 0 and (not CUT or s.pro)` | right: keeps the `leibniz` mutant out of `weighted` |
| `columns = bool(CUT) and "chain" in kw`, and `logs` | **flag test wrong**: `kw` holds every `--name=value`, so `--chain=0` is true. First solution, M = 7: `--chain=0` and `--chain=1` print the same lines (errors 6.2×10⁻⁶, Z 0.6853), unlike no flag (8.4×10⁻⁵, 0.6854) |
| `else: gV = mt.gamma(); … errV = gV * Tc …` | right; without `--cut` it is the old `gam` |
| `zw += XA * (… (0.0 if columns else gam)) + (errV[-1] if columns else 0.0)` | right (change 2) |
| `Zc[:-1] += cut + errf + errV[:-1]` (not in the diff) | right: per column; w's in `zw` |
| `cut_exponential`: `(0.0 if "chain" in kw else Ee * lam ** (N + 1))` | right, and valid without the option |
| `rounding_check.py`: `gam = mt.gamma()` | right, but see §5 |

Proposed diff (tested: with it `--chain=0` prints the old lines, first solution, M = 7):

```diff
+CHAIN = kw.get("chain") == "1"            # --chain=0 and no flag are the same
-… (0.0 if "chain" in kw else Ee * lam ** (N + 1)) …
+… (0.0 if CHAIN else Ee * lam ** (N + 1)) …
-        columns = bool(CUT) and "chain" in kw
+        columns = bool(CUT) and CHAIN
```

## 4. Numbers (`chain_review_check.py`, 48 columns, 256 bits, python-flint)

Each run is the program's own closing, then the check at the centre it saved. Weights: the real ones of `bounds` (X′
column sums on the block rows, 1 to 6×10¹⁰), unit, and random. The error is the column sum of wt·|V₆₄ − V|, V formed in
256 bits from the same float64 fields and an **exact** b, a (from float64 ρ and w). It holds the rounding of every
factor, the starting rounding of b and a included, which `rounding_check.py` does not (its chains share float64 b, a).

| M | closes (Z, radius) | rounding_check | largest error / (gamma · weighted) | / (my Γ · my chain) | error / weighted | peak RSS |
|---|---|---|---|---|---|---|
| 3 | 0.7646, 1.6×10⁻¹⁸ | not run | 1.60×10⁻⁴ | 2.39×10⁻³ | 2.3×10⁻¹⁶ | 97 MB |
| 5 | 0.7739, 2.5×10⁻¹⁸ | 3.9×10⁻⁴, exit 0 | 1.50×10⁻⁴ | 2.25×10⁻³ | 2.0×10⁻¹⁶ | not measured |
| 7 | 0.8948, 9.3×10⁻¹⁸ | not run | 1.37×10⁻⁴ | 2.06×10⁻³ | 1.8×10⁻¹⁶ | 157 MB |

With the exact ρ = 1/36 in place of float(ρ) the largest ratio is 1.5×10⁻⁴, 1.2×10⁻⁴, 1.2×10⁻⁴. The w column's is 2×10⁻⁵
to 8×10⁻⁵. The true error is 1.8 u of the weighted sum; the bound allows 11 700 u: it is loose by 6 000 to 9 000 and
sound. Part A: margin 15. Part C: my chain equals `weighted` to 9×10⁻¹⁶. Part D (wiring, §5): ok at M = 3, 5 and 7.

Controls of 9.3, rerun at M = 5: `rounding_check.py START 1/36 14 5 5 --cut=5` 3.908×10⁻⁴, exit 0; `--mutate=gam` 391,
exit 1. `--mutate=shift` DOES NOT CLOSE, exit 1; `--mutate=inverse` Z + Cr = 2.4153, exit 1. Without `--chain`: errors
9.4, Z = 9.78, exit 1. `trunc_cut_table.py --against=data/theorem_A_frequencies_second.csv` on my logs of M = 3 and 5:
agree, exit 0; `--mutate=unit`: both DIFFER, exit 1.

My planted faults, at M = 5 (each must exit 1; all do):

| mutant | what | caught by | exit |
|---|---|---|---|
| `bound_div` | the bound / 10⁷ | B (ratio 1.5×10³) | 1 |
| `gam_small` | `gamma()` / 10³ | A (margin 0.0) | 1 |
| `ref_shift` | b with 2j + 1 in the reference | B (ratio 9×10¹⁰) | 1 |
| `v_flip` | one V₆₄ entry × (1 + 10⁻⁶); × (1 + 10⁻⁹) passes: the slack hides it | B | 1 |
| `chain_flat` | my chain without the raise | C (0.66), D | 1 |
| `gam_drop`, `wt_one` | the program's own (§5) | D | 1, 1 |

## 5. The two faults the program does not notice

At M = 5 both close (`gam_drop`, `wt_one`: Z = 0.7739, Z + Cr = 0.7743, as the run). Only "errors" fall (0.40 → 0.29)
and the block column (0.4297 → 0.3567). Z is the column j > J + 1 (`high`), which carries `errf` and no `errV`. **9.3
says they close the program, which is true, but not that Z is unchanged, and that `rounding_check.py` "tests that
bound".** It tests gamma × `weighted(wt)` for weights of its own and never calls `bounds`, where the faults act: with
`--mutate=gam_drop` and with `--mutate=wt_one` it prints PASS and exits 0.

The smallest test is a charge check in `rounding_check.py` (tested: exit 0, and exit 1 for `gam_drop`, `wt_one`, `gam`):

```diff
-        o.update(z=Zc[:-1], zw=zw, …, aw=aw)
+        o.update(z=Zc[:-1], zw=zw, …, aw=aw, errV=errV, wt=wt)
 # rounding_check.py: add "--chain=1" to sys.argv; before "ok = worst < 1":
+o = s.bounds()
+charged = np.allclose(o["errV"], s.mt.gamma() * s.mt.weighted(o["wt"]), rtol=1e-9, atol=0)
+print(f"bounds() charges gamma * weighted(its weights): {'ok' if charged else 'FAIL'}"); ok = worst < 1 and charged
```

My Part D is the same test without touching the program: it runs `bounds()` twice, once with `Matrices.gamma` patched to
0, and compares each column's Z (and `zw`) with gamma × my chain to 10⁻⁶ of it plus Z's own rounding.

## 6. Section 9.3, sentence by sentence

- **Table.** M, J, Z, radius, Δ_M and ω_M/ω∞ equal the CSV (Δ_err 9.35×10⁻¹⁹ for 9.34×10⁻¹⁹ at M = 5, 7.79×10⁻¹⁹ for
  7.61×10⁻¹⁹ at M = 3; M = 7 equal). The column ρ is in no CSV, only in the logs.
- **"three minutes, 0.2 GB".** conv.py 10 s, nk_point 61 s (M = 5), 56 s (M = 3), 90 s (M = 7); peak 0.16 GB.
- **"‖X′A‖ about 10⁹ against 6×10⁴".** 1.0×10⁹ (M = 5), 4.3×10⁸ (M = 3), 1.2×10⁹ (M = 7); 5.8×10⁴ at the first solution.
- **"three terms … too large".** One norm for the rounding gave errors 9.4 at M = 5; by columns 0.40, of which 0.287 is
  `XA·Op·10⁻¹³`. That constant covers rounded inputs and is 72 to 92% of "errors" in all four runs (from the printed
  ‖X′A‖ and Op); nothing derives it.
- **Full Δ 1.496022781007737** is in A_all_second.md. **Checks that can fail:** reproduced (§4) but 4.1×10⁻⁴ and 410.
- **Against Theorem A.** The enclosures agree at M = 3, 5; the program's balls (≤ 8.4×10⁻¹⁹) lie inside the boxes (width
  4×10⁻¹⁷ and 2×10⁻¹⁶), so agreement is to the boxes. "Their ω/ω∞ are 1.12859250448639894 and 1.10297418270146232" are
  midpoints of the CSV's boxes, not values; M = 7 has no Theorem A zero. Say "the boxes contain".
- **The claim** (a zero of the M-system in a ball of the stated radius, unique in it) is what `CLOSES` prints: R + (Z −
  1) r + C r²/2 < 0 and Z + Cr < 1 (0.7650, 0.7743, 0.8970). That F_M is the M-system is 9.2's, not this review's.
- **Third solution.** I ran M = 3, ρ = 1/38, J = 180, J_c = 230, dN = 180 (the text gives none; my guess): ‖X′A‖
  2.0×10¹¹, errors 6.2×10², Z = 624.2 (not 625). Of the 620, `XA·Op·10⁻¹³` is 571 and the matrices' bound (`errV`, Part
  D) is 41. "Needs matrices in more than double precision" holds, since 41 ≫ 1 even if the 10⁻¹³ went (my check puts the
  true rounding at 10⁻⁴ of the bound, so a tighter count would still leave 41/15 = 2.7). The number 625 does not show
  it.

## 7. Step 7: the first solution without `--chain`

`nk_point.py START inf 60 7 --Jc=130 --Mc=7 --cut=7 --M2=16 --rho=41/1024 --goal=1e-20`, the file before 7ae929694 and
the current one, times and the code hash removed: 7 lines each, `diff` empty. The hash line differs, as it must.

## 8. What is not done, and text to change

- Not done: `rounding_check.py` at M = 3 and 7; change 2 left out at M = 3 and 7; the 10⁻¹³ of `errf` is not re-derived
  (my check shows only that rounded inputs stay below it). No run took over 5 minutes; the third solution in more than
  double precision would be a run of hours, not for this machine.
- **9.3:** "`--chain=1` (any other value, or none, leaves it off)"; "`rounding_check.py` tests gamma × `weighted`; the
  charge check tests that `bounds` uses it"; state J_c, dN and the split of the third solution's error; "Not reviewed" →
  this note.

## 9. Reproduce

From `solver/inner_conv`, after the commands of 9.3 (the closing with `--save=c5.json` added):

    python3 chain_review_check.py c5.json 1/36 125 5 5 --Jc=175 --Mc=5 --dN=160 --d1=70        # exit 0, 150 s
    python3 chain_review_check.py c5.json 1/36 125 5 5 --Jc=175 --Mc=5 --dN=160 --d1=70 --only=D --mutate=gam_drop   # exit 1
