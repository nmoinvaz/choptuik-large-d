# REPORT #89: bordering the horizon series at order 27 (wip/i89-border)

## Verdict
The idea fails the bar (*numerical evidence*). ‖A‖ stays at least 1.3·10¹⁵ at ρ_h = 0.54 (3.8·10¹⁵ at 0.51), above 10¹².
Bordering {27} cuts the finite Green function by 200 and {24 to 30} by 2.4·10⁴ (order 19, X: 2.1·10¹⁴ to 1.0·10¹² and
9.0·10⁹), and Newton converges at D* = 50.2759 where the unbordered one does not. But the join's response to an order-19
impulse is 1.30·10¹⁵ for no border, {27} and {24 to 30} alike (equal to 4 digits, as the Schur complement of the bordered
Jacobian predicts), and the large number reappears in ‖Y_b‖: 1.1·10⁵, 4.7·10⁹, 3.4·10¹². The weight scan leaves 5·10¹³ at best.
The growth comes from the series' own binomial-like growth for n = 48 (per-order ratio near 1 + n/q, peak at q = 53), not from
one divisor, the product of inverses, or non-normality of L_k.

## Commits (branch wip/i89-border, from origin/main 978b84b3)
| commit | title |
|---|---|
| a07af0f3 | join2_border: add the bordered horizon recurrence and join (#89) |
| d6d0ed63 | join2_border: add the response profile and L_k conditioning modes (#89) |
| 213a39a5 | join2_border: store the measured CSVs, Newton at D*, weight scan (#89) |
| 1a32db89 | notes: add 13.9, bordering the horizon series at order 27 (#89) |
| (last)   | REPORT_89c.md (t5 drops it) |

The notes commit also holds the regenerated `SOFTWARE.md` folder list (`make_doc_index.py write`; the folder's file count
went from 14 to 15) so that `make_doc_index.py check` exits 0: a file the task did not name.
The first three commits have a title only, no body.

## Commands (all in solver/factored_s/, python venv-1274, nice 19, 1 process, 1 thread)
| command | exit | decisive line |
|---|---|---|
| `join2_radii.py --green --impulses=X:0:19 --rho_h=0.54` (13.8.6, baseline) | 0 | colnorm_R 2.985e13, at 0.54 2.117e14, join 1.297e15 |
| `join2_border.py --check --border=27` (D 50.28, ks 100, K 160, 1000 bits) | 0 | 5 PASS; \|B₂⁻¹\| 0.331 vs 1138.47 |
| `--check --mutate=row` | 1 | Newton part FAIL, z off by 4.4e-13 |
| `--check --mutate=vec` | 1 | zero parts PASS (9.7e-235), \|B₂⁻¹\| 1138.47 FAIL |
| `--measure --border=none` (vs resolvent CSV) | 0 | 0 FAIL |
| `--measure --border=none --mutate=shift` | 1 | colnorm_R 1.362e13 against 2.98e13 |
| `--measure --border=27`, `--border=24:30` (orders 12,16,19,20,24,27) | 0, 0 | ‖Y_b‖ 4.722e9, 3.375e12; join_z 1.30e15 |
| `--newton` at 50.27, 50.2759, 50.28 × unbordered, 27, 24:30 | 1,1,0 (unbordered); 0 (all bordered) | 50.2759 unbordered F_s 7.7e-4, bordered 1.65e-241 |
| `--diag --from=12 --qmax=40` | 0 | Π‖L⁻¹‖ ≤ 1.6e-8; κ(L₂₇) 86.6 |
| `--profile --impulses=X:0:12,X:0:19` (none, 24:30) | 0, 0 | peak of response·0.54^q at q = 53 |
| `--measure --orders=12,19 --rho=0.51..0.72` (none, 24:30) | 0, 0 | best weight leaves 5.1e13 (24:30) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 155 files gained prose lines over 120 |
| `proof_status_lint.py`; `check_links.py`; `make_doc_index.py check`; `check_la_sites.py` (solver/proof) | 0; 0; 0; 0 | 0 broken links; check: pass; 0 left |

Unbordered Newton exits 1 by design when it does not converge. Times: a bordered `--measure` takes about 10 min.

## What is not done
Orders below 12, the {27} border off ρ = 0.54, components 1 and 2, the centre's columns, any radius or certificate. No arb
enclosure was made, so nothing here is *certified*. The `--newton` start is one seed (δ = 1e-3).

## Wrong or loose in the notes
1. 13.8.6's `--green` command needs the full resolvent CSV. `resolvent_h_all.csv` in the raw folder is a sample without
   order 19 (KeyError ('X', 0, 19)); the full one is the concatenation of `radii/hall_*.csv`.
2. 13.8.5 says Newton converges at 50.27. From a start 1e-3 off the stored zero it does not (F_s 5.1e-3 after 12 steps),
   so that statement holds for its own start only. The stored state at 50.2759 has F_s 2.5e-4, it is not a zero.
3. Forecast error of mine, in 13.9: I expected the bordered G to fall only by 1/σ_min and the join move to fall too.

## Proposed findings row
`#89 bordering order 27 (D 50, M 3): G falls 200x ({27}) and 2.4e4x ({24 to 30}) but the join move stays 1.3e15 and ‖Y_b‖ rises to 4.7e9 and 3.4e12, so ‖A‖ ≥ 1.3e15, bar 1e12 not met; growth is binomial-like in n, not one divisor (numerical evidence), wip/i89-border 13.9.` (about 290 characters)

## Proposed issue comment
Bordering the horizon series at order 27 (and at 24 to 30) does not remove the large number (*numerical evidence*, D 50, M = 3). The finite Green function falls by 200 and 2.4·10⁴, and Newton converges at D* = 50.2759 where the unbordered one does not. The join's response to an order-19 impulse stays at 1.3·10¹⁵ (weight 0.54) for every border, and the large number moves into the bordered join's inverse (1.1·10⁵ to 4.7·10⁹ and 3.4·10¹²). So ‖A‖ ≥ 1.3·10¹⁵, above the 10¹² bar. The weight scan leaves 5·10¹³ at best. The growth is the series' own for n = 48 (per-order ratio near 1 + n/q), not one divisor. Branch wip/i89-border, notes/FACTORED_FORM_S.md 13.9, numbers in `solver/factored_s/join2_border_*.csv`.
