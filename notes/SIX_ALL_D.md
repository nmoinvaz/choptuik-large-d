# Solution 6 at every D from 46 up: one polynomial in 1/(D - 2) (#1326)

Numerical evidence.

**Period.** `python3 solver/inner_conv/six_poly.py D...` prints Δ of solution 6 for any D from 46 to `inf`. It is the
polynomial in x = 1/(D - 2) through 20 solves of the center series, at D_j = 2 + 88/(1 + cos(πj/19)). The rows are in
`solver/inner_conv/data/nodes_six.csv`, with M 49 and J 210 from D 54 up and M 57 and J 250 below. The largest change of
Δ at a node's last step in M or J is 3.1×10⁻¹⁰, at D 54.5 (M 41 to 49).

**Checks.** `python3 solver/inner_conv/six_poly.py --check --only=held,direct` compares it with solves that are not
nodes. D 300, 100 and 50 are met to 3.7×10⁻¹⁴, and D 71.84, 62.97 and 200 to 1.1×10⁻¹⁴. These solves use
the M and J of the nodes, so they test the polynomial, not the truncation. Each node is within 3.6×10⁻¹³ of the
polynomial through the other 19. `--mutate=node` moves one node by 10⁻⁵ and exits 1.

**Grid rows.** 27 rows of `hp/data/solutions_all_D.csv` graded solved, D 62.4 to 71.8, miss the polynomial by 1.0×10⁻⁶
to 2.0×10⁻⁶. They are march rows at M 48. The direct solves at D 62.97 and 71.84 lie on the polynomial, so the march
rows are off; the cause was not looked for. `six_poly.py --regrade` lists the rows that take their miss as error
(`solver/inner_conv/data/nodes_six_regrade.csv`).
