# Which form of the all-harmonics certificate reaches D 40 to 60 (#89, #361)

Float64 forecasts for the second program (`nk_box_second.py`, proof/A_all_box_second.md) below D 200. Nothing here is
a certificate. Every number is *numerical evidence* (float64, M 13 harmonics and 90 powers unless said) from the
scripts `solver/inner_conv/low_symbol.py` and `low_symbol_plot.py`; the *certified* range is still D 200 (first
program) and D 279.8 (second program), as in [proof/A_finite_D.md](../proof/A_finite_D.md).

## Verdict

**No form of the present space reaches D 60, and the present form does not close at D 100 (high powers 0.954, next
column 9.5, wide 1.77; the memory, 1.27 GB, and the time, 27 min, are not the limit).** The far operator acts at high
powers as multiplication by e c²/u, and the size of that symbol in the norm decides the lowest D. Its best value
barely moves with D (53 to 57 for the present form over D 40 to 200), so the lowest D follows from e alone:

| form of the norm | Op_eff at D 60 | lowest D, J 90 | J 120 | J inf | h < 0.75 at J 90 |
|---|---|---|---|---|---|
| 1, product of norms, any disc (present) | 54.8 | 93 | 83 | 63 | 123 |
| 3a, norm of the product, ‖c²‖ | 48.1 | 78 | 71 | 55 | 101 |
| 2, disc in v = u/(u + a), a 0.10 | 41.8 | 64 | 59 | 48 | 82 |
| 3b, ‖c¹⁶‖^(1/8) | 30.9 | 44 | 42 | 36 | 55 |
| floor of every norm built from the values of c: sup \|c\|² | 29.2 | 41 | 39 | 34 | 51 |

"Lowest D" is where (1/(2J+3) + e) Op_eff = 0.9, the high-power bound of Lemma 7 without its small d0 term. The
columns next to the block add to it, so the last column of the table takes h < 0.75 (a choice, not a measurement). A
larger disc in u gives nothing: the best radius of way 1 is r 0.040, the certificate's 41/1024, at every D of the
table (low_symbol.csv).

**The one route that reaches D 40 to 60 is a weighted ℓ² norm (the Hardy space of the torus) for the far space.**
Multiplication by c has norm sup \|c\| there, exactly, and the column norms agree (section 2). It is not a Banach
algebra, so it is a new space and Lemmas 3 to 8 have to be derived again. That is a conjecture about a route, not a
result.

## 1. The symbol (`data/low_symbol.csv`, graph `data/low_symbol.svg`)

A unit at power q ≥ J + 2 returns, to leading order, (1/(2q+1) + e) c² h/u. Op_eff is the norm of c² (in the form
named) over the radius r. Best value over r, at J 90 powers and M 13:

| D | 1 | 3a | 3b | sup | needed for h < 0.9 at J 90 |
|---|---|---|---|---|---|
| 200 | 57.4 | 49.9 | 32.6 | 29.0 | 85.6 |
| 100 | 56.2 | 49.1 | 31.7 | 29.0 | 57.4 |
| 60 | 54.8 | 48.1 | 30.9 | 29.2 | 39.6 |
| 50 | 54.1 | 47.7 | 30.4 | 28.0 | 34.2 |
| 40 | 53.3 | 47.2 | 29.7 | 27.7 | 28.3 |

The column sup takes its best value at r 0.055 to 0.06, where the near system does not contract. At the certificate's r
41/1024 it is 36.4, 36.5 and 36.6 at D 100, 60 and 40 (low_symbol.csv). So its "lowest D 41" cannot be reached at that
radius. [A_far_weighted.md](../proof/A_far_weighted.md) has the bound that belongs to it: below 0.9 down to D 59 at J
90.

- Control: nk_point.py's bracket (‖c‖²/ρ + d0 back/(J+3)) is 59.64 here at D 200, ρ = 41/1024, J 76; its stored value
  is 59.66.
- The v rows (D 60, M 13, J 90) come from `conv_v.py` states, whose series in v converge only for a ≤ 0.10: a 0.12 and
  0.14 stop at a residual of 3e-6 and 1e-1. Best (1 - v)c² norm over a r: 52.5 at a 0.06, r 0.7; 41.8 at a 0.10, r
  0.5.
- Way 2 would also need the whole certificate in v: block, columns next to it and the u E terms. Not done.

## 2. The far column is above 1 in ℓ¹ at D 60

`data/low_columns.csv`: K^m h, h a unit at power 91 (J + 1 at J 90), harmonic 1; ℓ¹ weighted by r^(p - q). K h is
checked against the central difference of Φ (relative 6e-8; with e off by 1% 1.6e-3).

| D | r | exact ℓ¹, m = 1 | abs ℓ¹ | ℓ², m = 1 | ℓ², m = 6 |
|---|---|---|---|---|---|
| 200 | 0.040 | 0.527 | 0.615 | 0.281 | |
| 100 | 0.040 | 0.771 | 0.891 | 0.418 | |
| 60 | 0.040 | 1.095 | 1.254 | 0.604 | 0.114 |
| 60 | 0.055 | 1.220 | 1.660 | 0.464 | 0.029 |
| 40 | 0.040 | 1.502 | 1.703 | 0.843 | 0.845 |
| 40 | 0.055 | 1.607 | 2.118 | 0.647 | 0.219 |

- The exact ℓ¹ column falls with m at D 60 (1.09, 0.94, 0.81, 0.66, 0.54, 0.44) but the first power is above 1, which
  is what the certificate's Lemma 7 has to bound, with no Neumann series over the far space. A bound of absolute
  values (abs) grows with m.
- In ℓ² every column is below 1 at D 40 to 200 and falls with m at r 0.055. At D 40, r 0.04 it rises again (0.75 to
  0.85 over m = 3 to 6), so the radius matters there; the N 151 truncation is not excluded for that row.
- The ℓ² column is the norm of one column, so it is a lower bound of the operator norm, not a proof that the norm is
  below 1.

## 3. The whole bound for the present form (D 100, M 33, J 84)

`nk_forecast.py` on the M 33 centre of D 100 (state of the conv.py chain, Δ 1.74502648443 as in the table), rho
41/1024, J 84 powers, harmonics M 33 and M2 61 (raw log I89-low-dh370/`fc100.log`). Time 27.0 min, peak
memory 1.27 GB.

| quantity | value | needed |
|---|---|---|
| block | 0.2033 | < 1 |
| next columns | 9.53 (the cut term 9.2) | < 1 |
| high powers (Lemma 7) | 0.9543 | < 0.9 |
| wide, M2 61 / 91 / 121 / 141 | 4.2e4 / 107 / 2.43 / 1.77 | < 1 |
| err of the centre | 1.9e-2 | tiny |

The high-power bound agrees with the symbol (section 1: way 1 closes at D 93 for J 90). The next and wide bounds fail
because the M 33 centre has err 1.9e-2 at D 100 (D 200 has far less) and the cut term carries it; a centre with more
harmonics is needed first. That is untested: I did not run M 45 or M 61 centres. The ±: none, one float64 run.

## 4. Why there is no certificate

Step 4 asks for a certificate at the lowest D that the forecast closes, if that is at most 100, in under 6 GB and 4
hours. The symbol closes the high powers of the present form at D ≥ 93 (J 90) or 83 (J 120), and the whole bound at D
100 fails in three columns (section 3), so no D at most 100 is closed for it. I wrote no certificate code. The memory
is not the reason: 1.27 GB at D 100. 3b and the ℓ² route are not forms of the present space.

## 5. What would

1. A weighted ℓ² norm for the far space, with the block and the columns next to it kept in ℓ¹. The far operator is
   bounded by α sup \|c\|²/ρ plus the terms of Lemma 7 that carry dc and dZ, and the quadratic remainder needs ‖h h‖
   with h in a space that has the ℓ¹ part of the algebra. Open: that remainder, and the near columns, which also grow
   as e grows (block 0.16 at D 200 with M 13 and 0.20 at D 100 with M 33, from fc200_a.log and fc100.log).
2. J 120 powers with the present form and a centre with more harmonics, down to D ≈ 85 by the symbol. Memory at J 120 is
   not forecast; J 84 at D 100 took 1.27 GB.

## 6. Reproduction (from the repository root, states from `conv.py`)

```
conv.py zero first 40 0.06 5,9 --out=z0.npz
conv.py go z0.npz 9:60:0.05:inf,13:90:0.05:inf,13:90:0.05:200,13:90:0.05:100,13:90:0.05:60,13:90:0.05:50,13:90:0.05:40 --name=first --out=u
conv_v.py go u_13_90_60.npz 13:90:0.06:60 --from=conv --out=v          (then a 0.08 and 0.10 from it, --out=va0.08, va0.10)
python3 solver/inner_conv/low_symbol.py table u_13_90_{200,100,60,50,40}.npz --v=v_13_90_60.npz,va0.08_13_90_60.npz,va0.10_13_90_60.npz --out=solver/inner_conv/data/low_symbol.csv
python3 solver/inner_conv/low_symbol.py columns u_13_90_{200,100,60,40}.npz --out=solver/inner_conv/data/low_columns.csv
python3 solver/inner_conv/low_symbol_plot.py
python3 solver/inner_conv/low_symbol.py check --u=u_13_90_200.npz --v=v_13_90_60.npz [--mutate=e|abs|denominator]       exit 0; the three controls exit 1
```
